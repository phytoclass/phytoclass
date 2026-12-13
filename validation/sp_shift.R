suppressMessages(library(phytoclass))
base <- suppressWarnings(simulated_annealing(Sp, verbose = FALSE, test_absent = "off"))
tl <- trade_limits(base); top <- tl$pairs[1, ]   # receiver Diatoms-2, donor Haptophytes
keep <- rownames(base[["F matrix"]]) != "Pro"
F0 <- base[["F matrix"]][keep, ]; F0 <- F0[, colSums(F0) > 0]; C0 <- as.matrix(base[["Class abundances"]])[, rownames(F0)]; rec <- top$receiver; don <- top$donor
grp <- list(DH = c(rec, don)); res <- NULL
for (pos in c("low end", "fitted", "high end")) {
  a <- switch(pos, "low end" = top$max_shift, fitted = 0, "high end" = top$min_shift) * 0.98
  Ct <- C0; Ft <- F0
  Ct[, rec] <- C0[, rec] + a * C0[, don]; Ct[, don] <- (1 - a) * C0[, don]
  Ft[don, ] <- (F0[don, ] - a * F0[rec, ]) / (1 - a)
  for (rep in 1:6) {
    set.seed(500 + rep)
    X <- Ct %*% Ft; S <- as.data.frame(pmax(X * exp(matrix(rnorm(length(X), 0, 0.05), nrow(X))) + matrix(rnorm(length(X), 0, 0.002), nrow(X)), 0))
    warned <- FALSE
    r <- withCallingHandlers(simulated_annealing(S, (F0 > 0) * 1, do_matrix_checks = FALSE, verbose = FALSE,
           uncertainty = TRUE, class_groups = grp),
         warning = function(w) { if (grepl("separated", conditionMessage(w))) warned <<- TRUE; invokeRestart("muffleWarning") })
    tot <- S$Tchla; Ctr <- Ct / rowSums(Ct) * tot
    E <- as.matrix(r[["Class abundances"]]); L <- as.matrix(r[["Class abundances lower"]]); U <- as.matrix(r[["Class abundances upper"]])
    t2 <- r$identifiability; row <- t2[t2$receiver == rec & t2$donor == don, ]
    res <- rbind(res, data.frame(truth = pos, rep = rep, warned = warned,
      true_hapto = median(Ctr[, don] / tot) * 100, est_hapto = median(E[, don] / tot) * 100,
      err_hapto = mean(abs(E[, don] - Ctr[, don]) / tot) * 100,
      err_sum = mean(abs(E[, don] + E[, rec] - Ctr[, don] - Ctr[, rec]) / tot) * 100,
      cov_hapto = mean(Ctr[, don] >= L[, don] & Ctr[, don] <= U[, don]),
      cov_sum = mean(Ctr[, don] + Ctr[, rec] >= r[["Group abundances lower"]]$DH & Ctr[, don] + Ctr[, rec] <= r[["Group abundances upper"]]$DH),
      range_low = row$donor_low, range_high = row$donor_high))
  }
}
saveRDS(res, "shift.rds")
print(aggregate(. ~ truth, res[, -2], function(v) round(mean(v), 2)))
