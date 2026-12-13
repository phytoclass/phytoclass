# Accuracy of the automatic test for absent groups (test_absent) in Sp-based simulations.
# Usage: Rscript absent_test.R Syn   (or Dinoflagellates-1); needs truth_sp.rds from make_truth_sp.R
suppressMessages(library(phytoclass))
grp <- commandArgs(TRUE)[1]
tr <- readRDS("truth_sp.rds"); F0 <- tr$F0; C00 <- tr$C0; Fpat <- (F0 > 0) * 1; cls <- colnames(C00)
cfgs <- list(off = list(test_absent = "off"), ev0 = list(test_absent = "remove", absent_evidence = 0),
             ev5 = list(test_absent = "remove", absent_evidence = 5), ev10 = list(test_absent = "remove", absent_evidence = 10))
res <- NULL
for (lvl in c(0, 0.01, 0.05)) for (rep in 1:8) {
  C0 <- C00; C0[, grp] <- 0; C0[, grp] <- lvl / (1 - lvl) * rowSums(C0)
  set.seed(5000 + rep + 100 * lvl * 100); X <- C0 %*% F0
  S <- as.data.frame(pmax(X * exp(matrix(rnorm(length(X), 0, 0.05), nrow(X))) + matrix(rnorm(length(X), 0, 0.002), nrow(X)), 0))
  tot <- S$Tchla; Ctr <- C0 / rowSums(C0) * tot
  for (cf in names(cfgs)) {
    r <- suppressMessages(suppressWarnings(do.call(simulated_annealing, c(list(S, Fpat, do_matrix_checks = FALSE, verbose = FALSE), cfgs[[cf]]))))
    E <- as.matrix(r[["Class abundances"]])[, cls]
    rm <- if (is.null(r$absent_test)) character(0) else r$absent_test$class[r$absent_test$removed]
    res <- rbind(res, data.frame(group = grp, level = lvl, rep = rep, cfg = cf, err_all = mean(abs(E - Ctr) / tot) * 100,
      err_group = mean(abs(E[, grp] - Ctr[, grp]) / tot) * 100, removed_group = grp %in% rm,
      removed_other_present = sum(setdiff(rm, grp) %in% cls[colMeans(Ctr / tot) > 0.005])))
  }
}
saveRDS(res, sprintf("acc_%s.rds", grp))
a <- aggregate(cbind(err_all, err_group, removed_group, removed_other_present) ~ level + cfg, res, mean)
a$cfg <- factor(a$cfg, names(cfgs)); print(a[order(a$level, a$cfg), ], digits = 3, row.names = FALSE)
