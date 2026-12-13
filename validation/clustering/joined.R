# Joined datasets: m sub-datasets, each with its own ratio matrix drawn within the
# published ranges (its own "seed ratios"), pooled and then clustered.
source("simlib.R"); source("cluslib.R"); source("cluster_markers.R")
part <- as.integer(commandArgs(TRUE)[1])
jobs <- expand.grid(rep = 1:5, m = c(2, 3), community = c("same", "different"), stringsAsFactors = FALSE)
jobs <- jobs[seq(part, nrow(jobs), by = 2), ]
fitC <- function(S, lab) { if (length(unique(lab)) < 2) lab <- NULL
  suppressMessages(suppressWarnings(simulated_annealing(S, Fs, do_matrix_checks = FALSE, verbose = FALSE, test_absent = "off", clusters = lab)))[["Class abundances"]] }
bc_feats <- function(S) { b <- S[, -ncol(S), drop = FALSE]; b[b == 0] <- 1e-6; b <- b / S[, ncol(S)]; sapply(b, bc) }
purity <- function(lab, truth) { tb <- table(lab, truth); sum(apply(tb, 1, max)) / length(truth) }
f0 <- sprintf("joined_%d.rds", part); res <- if (file.exists(f0)) readRDS(f0) else NULL
for (j in seq_len(nrow(jobs))) {
  if (!is.null(res) && any(res$rep == jobs$rep[j] & res$m == jobs$m[j] & res$community == jobs$community[j])) next
  m <- jobs$m[j]; set.seed(3000 + 100 * m + 10 * (jobs$community[j] == "different") + jobs$rep[j]); n <- 120
  src <- rep(seq_len(m), length.out = n)
  Fl <- lapply(seq_len(m), function(i) { F <- lo; F[act] <- exp(runif(sum(act), log(lo2[act]), log(hi[act]))); F[, "Tchla"] <- 1; F })
  shapes <- lapply(seq_len(m), function(i) if (jobs$community[j] == "same") rep(0.6, 8) else 0.6 * exp(rnorm(8, 0, 1)))
  g <- t(sapply(src, function(s) rgamma(8, shapes[[s]]))); Ct <- g / rowSums(g) * exp(rnorm(n, -.5, .8)); colnames(Ct) <- cls
  X <- t(sapply(seq_len(n), function(i) Ct[i, ] %*% Fl[[src[i]]]))
  S <- as.data.frame(addnoise(X)); colnames(S) <- colnames(Fs); Ctrue <- Ct / rowSums(Ct) * S$Tchla
  t0 <- proc.time()[3]
  cur <- current_cluster(S, 25)
  zm <- suppressMessages(cluster_markers(S, Fs, kmax = 4, do_matrix_checks = FALSE))
  cvc <- cv_features(S, Fs, bc_feats(S), kmax = 4)
  gain <- cvc$loss[1] - cvc$loss; okk <- which(seq_along(gain) > 1 & is.finite(gain) & is.finite(cvc$se) & gain > 2 * cvc$se)
  kc <- if (length(okk)) okk[which.max(gain[okk])] else 1
  set.seed(1); comp <- if (kc == 1) rep(1L, n) else kmeans(scale(bc_feats(S)), kc, nstart = 20)$cluster
  parts <- list(none = rep(1L, n), current = cur, markers = zm$labels, composition_tested = comp, true_sources = src)
  e <- sapply(parts, function(l) err(fitC(S, l), Ctrue))
  row <- data.frame(jobs[j, ], t(round(e, 3)), k_current = length(unique(cur)), k_markers = zm$k, k_comp = kc,
                    pur_current = purity(cur, src), pur_markers = purity(zm$labels, src), pur_comp = purity(comp, src),
                    secs = round(proc.time()[3] - t0))
  res <- rbind(res, row); saveRDS(res, sprintf("joined_%d.rds", part)); print(row)
}
file.create(sprintf("j%d.done", part))
