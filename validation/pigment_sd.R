# Calibration of pigment_sd: half the samples measured with 3% noise, half with 20%.
# Usage: Rscript pigment_sd.R  (writes het.rds); then Rscript figures_pigment_sd.R
suppressMessages(library(phytoclass))
Fs <- as.matrix(Fm); Fs[Fs > 0] <- 1; lim <- phytoclass:::Default_min_max(as.data.frame(min_max), Fs)
act <- Fs > 0 & colnames(Fs)[col(Fs)] != "Tchla"; lo <- hi <- 0*Fs; lo[Fs > 0] <- lim[[1]]; hi[Fs > 0] <- lim[[2]]
res <- NULL
for (rep in 1:10) {
  set.seed(6000 + rep); n <- 30
  Ft <- lo; Ft[act] <- exp(runif(sum(act), log(pmax(lo[act], 1e-3*hi[act])), log(hi[act]))); Ft[, "Tchla"] <- 1
  g <- matrix(rgamma(n*8, .6), n, 8); Ct <- g/rowSums(g)*exp(rnorm(n, -.5, .8)); colnames(Ct) <- rownames(Fs)
  rel <- rep(c(0.03, 0.20), length.out = n)                 # half the samples 3%, half 20% relative noise
  X <- Ct %*% Ft; S <- as.data.frame(pmax(X * (1 + matrix(rnorm(length(X)), n) * rel), 0)); colnames(S) <- colnames(Fs)
  Ctr <- Ct / rowSums(Ct) * S$Tchla
  sdm <- sweep(as.matrix(S) * 0 + 1, 1, rel, "*") * as.matrix(S)   # known absolute sd of each measurement
  for (cfg in c("default", "pigment_sd")) {
    args <- list(S, Fs, do_matrix_checks = FALSE, verbose = FALSE, uncertainty = TRUE, test_absent = "off")
    if (cfg == "pigment_sd") args$pigment_sd <- sdm
    r <- suppressWarnings(do.call(simulated_annealing, args))
    L <- as.matrix(r[["Class abundances lower"]]); U <- as.matrix(r[["Class abundances upper"]]); E <- as.matrix(r[["Class abundances"]])
    inside <- Ctr >= L - 1e-12 & Ctr <= U + 1e-12; frac <- Ctr / S$Tchla
    for (nl in c(0.03, 0.2)) { rows <- rel == nl
      res <- rbind(res, data.frame(cfg = cfg, noise = nl, rep = rep, cov_present = mean(inside[rows, ][frac[rows, ] >= 0.05]),
        cov_all = mean(inside[rows, ]), width = median(((U - L) / S$Tchla)[rows, ]) * 100, err = mean(abs(E - Ctr)[rows, ] / S$Tchla[rows]) * 100)) }
  }
}
saveRDS(res, "het.rds")
print(aggregate(cbind(cov_present, cov_all, width, err) ~ cfg + noise, res, function(v) round(mean(v), 3)))
