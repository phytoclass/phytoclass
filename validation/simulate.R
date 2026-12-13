suppressMessages(library(phytoclass))
part <- commandArgs(TRUE)[1]
addnoise <- function(X) pmax(X * exp(matrix(rnorm(length(X), 0, 0.05), nrow(X))) + matrix(rnorm(length(X), 0, 0.002), nrow(X)), 0)
Fs <- as.matrix(Fm); Fs[Fs > 0] <- 1; lim <- phytoclass:::Default_min_max(as.data.frame(min_max), Fs)
act <- Fs > 0 & colnames(Fs)[col(Fs)] != "Tchla"; lo <- hi <- 0*Fs; lo[Fs > 0] <- lim[[1]]; hi[Fs > 0] <- lim[[2]]
rows <- list()
if (part == "rand") {
  for (tau in c(0, 0.2)) for (rep in 1:12) {
    set.seed(2000 + rep + 100 * (tau > 0)); n <- 30
    Ft <- lo; Ft[act] <- exp(runif(sum(act), log(pmax(lo[act], 1e-3*hi[act])), log(hi[act]))); Ft[, "Tchla"] <- 1
    g <- matrix(rgamma(n*8, .6), n, 8); Ct <- g/rowSums(g)*exp(rnorm(n, -.5, .8)); colnames(Ct) <- rownames(Fs)
    X <- t(sapply(seq_len(n), function(i) { Fi <- Ft; Fi[act] <- Ft[act] * exp(rnorm(sum(act), 0, tau)); Ct[i, ] %*% Fi }))
    S <- as.data.frame(addnoise(X)); colnames(S) <- colnames(Fs)
    t1 <- system.time(r <- suppressWarnings(simulated_annealing(S, Fs, do_matrix_checks = FALSE, verbose = FALSE, uncertainty = TRUE)))[3]
    t2 <- system.time(o <- suppressWarnings(simulated_annealing_old(S, Fs, do_matrix_checks = FALSE, verbose = FALSE, seed = rep)))[3]
    cls <- colnames(Ct); tot <- S$Tchla; Ctr <- Ct / rowSums(Ct) * tot
    E <- as.matrix(r[["Class abundances"]])[, cls]; Eo <- as.matrix(o[["Class abundances"]])[, cls]
    rows[[length(rows) + 1]] <- data.frame(tau = tau, rep = rep, sample = rep(seq_len(n), 8), class = rep(cls, each = n),
      truth = as.vector(Ctr / tot), new = as.vector(E / tot), old = as.vector(Eo / tot),
      sd = as.vector(as.matrix(r[["Class abundances sd"]])[, cls] / tot),
      lower = as.vector(as.matrix(r[["Class abundances lower"]])[, cls] / tot), upper = as.vector(as.matrix(r[["Class abundances upper"]])[, cls] / tot),
      t_new = t1, t_old = t2)
  }
} else {
  tr <- readRDS("truth_sp.rds"); F0 <- tr$F0; C0 <- tr$C0; cls <- colnames(C0)
  for (rep in 1:12) {
    set.seed(3000 + rep); S <- as.data.frame(addnoise(C0 %*% F0)); colnames(S) <- colnames(F0)
    r <- suppressWarnings(simulated_annealing(S, (F0 > 0) * 1, do_matrix_checks = FALSE, verbose = FALSE, uncertainty = TRUE,
                                              class_groups = list(DH = c("Diatoms-2", "Haptophytes"))))
    tot <- S$Tchla; Ctr <- C0 / rowSums(C0) * tot; n <- nrow(S)
    G <- r[["Group abundances"]]$DH
    rows[[length(rows) + 1]] <- data.frame(rep = rep, sample = rep(seq_len(n), length(cls) + 1), class = rep(c(cls, "Diatoms + haptophytes"), each = n),
      truth = c(as.vector(Ctr / tot), (Ctr[, "Diatoms-2"] + Ctr[, "Haptophytes"]) / tot),
      new = c(as.vector(as.matrix(r[["Class abundances"]])[, cls] / tot), G / tot),
      sd = c(as.vector(as.matrix(r[["Class abundances sd"]])[, cls] / tot), r[["Group abundances sd"]]$DH / tot),
      lower = c(as.vector(as.matrix(r[["Class abundances lower"]])[, cls] / tot), r[["Group abundances lower"]]$DH / tot),
      upper = c(as.vector(as.matrix(r[["Class abundances upper"]])[, cls] / tot), r[["Group abundances upper"]]$DH / tot))
  }
}
saveRDS(do.call(rbind, rows), sprintf("gen_%s.rds", part))
