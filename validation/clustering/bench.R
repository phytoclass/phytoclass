source("simlib.R"); source("cluslib.R")
part <- as.integer(commandArgs(TRUE)[1])
km <- function(X, kmax, min_n) { if (is.null(X)) return(list()); X <- scale(X); X[!is.finite(X)] <- 0; set.seed(1)
  out <- lapply(2:kmax, function(k) kmeans(X, k, nstart = 20)$cluster); Filter(function(l) min(table(l)) >= min_n, out) }
jobs <- expand.grid(rep = 1:5, scenario = c("constant", "independent", "linked", "gradient"), mgdg = c(TRUE, FALSE),
                    stringsAsFactors = FALSE)
jobs <- jobs[seq(part, nrow(jobs), by = 2), ]
res <- NULL
fitC <- function(S, F, lab) { if (length(unique(lab)) < 2) lab <- NULL
  r <- suppressMessages(suppressWarnings(simulated_annealing(S, F, do_matrix_checks = FALSE, verbose = FALSE, test_absent = "off", clusters = lab)))
  r[["Class abundances"]] }
for (j in seq_len(nrow(jobs))) {
  d <- simulate(jobs$scenario[j], jobs$rep[j]); S <- d$S; F <- Fs
  if (!jobs$mgdg[j]) { drop <- c("ChlcMGDG18", "ChlcMGDG14"); S <- S[, setdiff(colnames(S), drop)]; F <- F[, setdiff(colnames(F), drop)] }
  t0 <- proc.time()[3]
  sp0 <- score_parts(S, F, list())
  cur <- current_cluster(S, 25)
  mk <- km(marker_features(S, F), 3, 25)
  rk <- km(residual_features(sp0$base, sp0$prep, sp0$w), 3, 25)
  set.seed(jobs$rep[j]); inits <- c(list(cur), mk, rk, list(sample(1:2, nrow(S), TRUE), sample(1:3, nrow(S), TRUE)))
  inits <- Filter(function(l) length(unique(l)) > 1 && min(table(l)) >= 25, inits)
  refs <- lapply(inits, refine, sp = sp0, min_n = 25)
  sc <- score_parts(S, F, c(list(oracle = d$oracle, current = cur), mk, refs))$delta
  dm <- if (length(mk)) sc[3:(2 + length(mk))] else numeric(0); dr <- sc[(3 + length(mk)):length(sc)]
  best_m <- if (length(mk)) mk[[which.max(dm)]] else rep(1L, nrow(S)); best_r <- refs[[which.max(dr)]]
  e <- c(none = err(fitC(S, F, NULL), d$Ctrue), current = err(fitC(S, F, cur), d$Ctrue),
         marker = if (length(mk)) err(fitC(S, F, best_m), d$Ctrue) else NA,
         refine = err(fitC(S, F, best_r), d$Ctrue), oracle = err(fitC(S, F, d$oracle), d$Ctrue))
  row <- data.frame(jobs[j, ], t(e), d_oracle = sc[["oracle"]], d_current = sc[["current"]],
                    d_marker = if (length(mk)) max(dm) else NA, d_refine = max(dr),
                    k_current = length(unique(cur)), k_marker = length(unique(best_m)), k_refine = length(unique(best_r)),
                    secs = proc.time()[3] - t0)
  res <- rbind(res, row); saveRDS(res, sprintf("bench_%d.rds", part)); print(row, digits = 3)
}
file.create(sprintf("b%d.done", part))
