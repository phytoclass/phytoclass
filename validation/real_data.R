suppressMessages(library(phytoclass)); library(ggplot2)
dir.create("figures", showWarnings = FALSE); dir.create("out", showWarnings = FALSE)
out <- list()
for (d in c("Sm", "Sp")) {
  set.seed(1)
  r <- withCallingHandlers(simulated_annealing(get(d), verbose = FALSE, uncertainty = TRUE, ndraws = 1000,
                           class_groups = list(DH = c("Diatoms-2", "Haptophytes"))),
                           warning = function(w) { message("WARNING ", d, ": ", substr(conditionMessage(w), 1, 140)); invokeRestart("muffleWarning") })
  out[[d]] <- r
  ggsave(sprintf("figures/real_%s_converge.png", d), r$converge_plot, width = 9, height = 6, dpi = 150)
  ggsave(sprintf("figures/real_%s_prior.png", d), r$prior_plot, width = 6, height = 4, dpi = 150)
  write.csv(r[["Class abundances"]], sprintf("out/R_%s_abund.csv", d)); write.csv(r[["Class abundances sd"]], sprintf("out/R_%s_sd.csv", d))
  write.csv(r$identifiability, sprintf("out/R_%s_ident.csv", d), row.names = FALSE); write.csv(r$precision, sprintf("out/R_%s_prec.csv", d))
  write.csv(r[["F matrix"]], sprintf("out/R_%s_F.csv", d)); write.csv(r[["Group abundances"]], sprintf("out/R_%s_group.csv", d))
  write.csv(r[["Group abundances sd"]], sprintf("out/R_%s_groupsd.csv", d)); write.csv(r$uncertainty$correlation, sprintf("out/R_%s_cor.csv", d))
  cat(d, "n =", nrow(get(d)), " RMSE", r$RMSE, " weighted", r[["Weighted RMSE"]], "\n")
  # structural checks
  stopifnot(all(is.finite(as.matrix(r[["Class abundances"]]))), all(as.matrix(r[["Class abundances lower"]]) <= as.matrix(r[["Class abundances upper"]]) + 1e-12),
            all(as.matrix(r[["Class abundances sd"]]) >= 0), abs(rowSums(r[["Class abundances"]][, colnames(r[["Class abundances"]]) != "Pro"]) +
            if ("Pro" %in% names(r[["Class abundances"]])) 0 else 0) > 0)
}
saveRDS(out, "real.rds")
