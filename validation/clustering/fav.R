# Favourable case for marker ratios: haptophytes present in every sample, regime
# shift on haptophyte ratios large. Compare none / oracle / marker k-means chosen by
# held-out loss (one-se rule), and how often k = 1 is chosen when nothing changes.
source("simlib.R"); source("cluslib.R")
part <- as.integer(commandArgs(TRUE)[1])
jobs <- expand.grid(rep = 1:6, scenario = c("constant", "independent"), stringsAsFactors = FALSE)
jobs <- jobs[seq(part, nrow(jobs), by = 2), ]
fitC <- function(S, lab) { if (length(unique(lab)) < 2) lab <- NULL
  suppressMessages(suppressWarnings(simulated_annealing(S, Fs, do_matrix_checks = FALSE, verbose = FALSE, test_absent = "off", clusters = lab)))[["Class abundances"]] }
res <- NULL
for (j in seq_len(nrow(jobs))) {
  sc <- jobs$scenario[j]; rep <- jobs$rep[j]
  set.seed(500 + rep + 50 * (sc == "constant")); n <- 120
  F1 <- lo; F1[act] <- exp(runif(sum(act), log(lo2[act]), log(hi[act]))); F1[, "Tchla"] <- 1
  F1["Haptophytes", c("ChlcMGDG18", "ChlcMGDG14")] <- hi["Haptophytes", c("ChlcMGDG18", "ChlcMGDG14")] * 0.6
  delta <- 0 * F1; delta[act] <- rnorm(sum(act), 0, 0.4); delta["Haptophytes", c("X19hex", "ChlcMGDG18")] <- c(0.5, -0.5)
  env <- if (sc == "constant") rep(0, n) else rbinom(n, 1, 0.5)
  g <- matrix(rgamma(n * 8, 0.6), n, 8); g[, 6] <- g[, 6] + 0.5; Ct <- g / rowSums(g) * exp(rnorm(n, -.5, .8)); colnames(Ct) <- cls
  X <- t(sapply(seq_len(n), function(i) Ct[i, ] %*% clip(F1 * exp(delta * env[i]))))
  S <- as.data.frame(addnoise(X)); colnames(S) <- colnames(Fs); Ctrue <- Ct / rowSums(Ct) * S$Tchla
  mf <- marker_features(S, Fs)
  cv <- cv_features(S, Fs, mf, kmax = 3)
  set.seed(1); Z <- scale(mf); lab <- if (cv$k == 1) rep(1L, n) else kmeans(Z, cv$k, nstart = 20)$cluster
  pur <- if (sc == "constant") NA else { tb <- table(lab, env); sum(apply(tb, 1, max)) / n }
  row <- data.frame(scenario = sc, rep = rep, none = err(fitC(S, 1), Ctrue), marker_cv = err(fitC(S, lab), Ctrue),
                    oracle = err(fitC(S, env + 1), Ctrue), k = cv$k, purity = pur,
                    cv_gain2 = unname(cv$loss[1] - cv$loss[2]), se2 = unname(cv$se[2]))
  res <- rbind(res, row); saveRDS(res, sprintf("fav_%d.rds", part)); print(row, digits = 3)
}
