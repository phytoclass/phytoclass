# Prochlorococcus uncertainty from DV chl a and Tchla measurement uncertainty (Sp).
# Expected median relative sd: 20%, 0%, 20%. Run with ND=1000 for the full test.
suppressMessages(library(phytoclass))
cat("version", as.character(packageVersion("phytoclass")), "\n")
cases <- list("Dvchla 20%, Tchla exact" = c(Dvchla = 0.2),
              "Dvchla exact, Tchla 20%" = c(Tchla = 0.2),
              "Dvchla 20%, Tchla 5%" = c(Dvchla = 0.2, Tchla = 0.05))
for (nm in names(cases)) {
  r <- suppressMessages(suppressWarnings(simulated_annealing(Sp, uncertainty = TRUE, ndraws = as.integer(Sys.getenv("ND", "400")),
         pigment_sd = cases[[nm]], verbose = FALSE, seed = 1)))
  u <- r$uncertainty
  pro <- grep("^Pro", colnames(r[["Class abundances"]]), value = TRUE)
  rel <- u$sd[, pro] / r[["Class abundances"]][, pro]
  cat(sprintf("%-26s Pro rel sd median %.1f%%\n", nm, 100 * median(rel, na.rm = TRUE)))
}
