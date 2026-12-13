# Truth for the Sp-based simulations: the 3.0.0.9003 fit to Sp, without Pro.
suppressMessages(library(phytoclass))
base <- suppressWarnings(simulated_annealing(Sp, verbose = FALSE, test_absent = "off")); keep <- rownames(base[["F matrix"]]) != "Pro"
F0 <- base[["F matrix"]][keep, ]; F0 <- F0[, colSums(F0) > 0]; C0 <- as.matrix(base[["Class abundances"]])[, rownames(F0)]
saveRDS(list(F0 = F0, C0 = C0), "truth_sp.rds")
