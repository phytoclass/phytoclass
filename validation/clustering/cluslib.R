# Box-Cox as in bestNormalize::boxcox (lambda by ML on [-1, 2], then standardised).
bc <- function(x) {
  ll <- function(l) { y <- if (abs(l) < 1e-8) log(x) else (x^l - 1) / l; n <- length(x)
    -n / 2 * log(var(y) * (n - 1) / n) + (l - 1) * sum(log(x)) }
  l <- optimize(ll, c(-1, 2), maximum = TRUE)$maximum
  y <- if (abs(l) < 1e-8) log(x) else (x^l - 1) / l; (y - mean(y)) / sd(y)
}
# The current Cluster(): Box-Cox pigment:Tchla, Ward, dynamic tree cut.
current_cluster <- function(S, min_n) {
  b <- S[, -ncol(S), drop = FALSE]; b[b == 0] <- 1e-6; b <- b / S[, ncol(S)]
  ndf <- sapply(b, bc); h <- hclust(dist(ndf), "ward.D2")
  as.integer(suppressMessages(dynamicTreeCut::cutreeDynamic(h, cutHeight = 70, minClusterSize = min_n, method = "hybrid",
    distM = as.matrix(dist(ndf)), deepSplit = 4, pamStage = TRUE, pamRespectsDendro = TRUE, useMedoids = FALSE,
    maxDistToLabel = NULL, maxPamDist = 50, respectSmallClusters = TRUE, verbose = 0)))
}
# Ward partitions with k = 2..kmax, keeping those whose clusters all have min_n samples.
ward_parts <- function(X, kmax, min_n) {
  X <- scale(X); X[!is.finite(X)] <- 0
  h <- hclust(dist(X), "ward.D2")
  out <- lapply(2:kmax, function(k) cutree(h, k)); names(out) <- paste0("k", 2:kmax)
  Filter(function(l) min(table(l)) >= min_n, out)
}
# Abundance-free features: log ratios between marker pigments found only in one class.
marker_features <- function(S, Fmat, min_detect = 0.6) {
  S <- as.matrix(S); pig <- setdiff(colnames(Fmat), "Tchla"); feats <- NULL
  for (k in rownames(Fmat)) {
    own <- pig[Fmat[k, pig] > 0 & colSums(Fmat[, pig, drop = FALSE] > 0) == 1]
    own <- own[own %in% colnames(S) & colMeans(S[, own, drop = FALSE] > 0) >= min_detect]
    if (length(own) < 2) next
    ref <- own[which.max(colMeans(S[, own, drop = FALSE]))]
    for (p in setdiff(own, ref)) {
      ok <- S[, p] > 0 & S[, ref] > 0; f <- rep(NA_real_, nrow(S)); f[ok] <- log(S[ok, p] / S[ok, ref])
      f[!ok] <- median(f, na.rm = TRUE); feats <- cbind(feats, f); colnames(feats)[ncol(feats)] <- paste0(p, "/", ref)
    }
  }
  feats
}
# Residuals of one fit, weighted, relative to the fitted value; first principal components.
residual_features <- function(base, prep, w, npc = 3) {
  F <- as.matrix(base[["F matrix"]]); C <- as.matrix(base[["Class abundances"]])
  fit <- C %*% F; R <- sweep(prep$S_norm - fit, 2, w, "*")
  pc <- prcomp(R, center = TRUE, scale. = FALSE); pc$x[, seq_len(min(npc, ncol(pc$x))), drop = FALSE]
}
# Score candidate partitions by log evidence relative to one cluster (common noise variance).
score_parts <- function(S, Fmat, parts) {
  prep <- phytoclass:::sa_new_prepare(S, Fmat, FALSE, NULL); w <- phytoclass:::sa_new_weights(prep, 30, 1)
  f1 <- function(lab, s2 = NULL) suppressMessages(suppressWarnings(phytoclass:::fit_pigments_prior(prep$S_norm, prep$Fmat, NULL,
          clusters = lab, do_matrix_checks = FALSE, weights = w, anneal = FALSE, sigma2 = s2, widen_bounds = FALSE)))
  base <- f1(rep(1L, nrow(S)))
  list(base = base, prep = prep, w = w,
       delta = vapply(parts, function(l) if (length(unique(l)) < 2) 0 else f1(l, base$sigma2)$score - base$score, numeric(1)))
}
# Clusterwise refinement: move each sample to the cluster whose ratio matrix fits it
# best (its abundances refitted by NNLS), refit, repeat. Stops if a cluster gets small.
refine <- function(lab, sp, min_n, iters = 8) {
  prep <- sp$prep; w <- sp$w
  ev <- phytoclass:::pigment_evaluator(prep$S_norm, w, "varpro", nrow(prep$S_norm))
  f1 <- function(l) suppressMessages(suppressWarnings(phytoclass:::fit_pigments_prior(prep$S_norm, prep$Fmat, NULL,
          clusters = l, do_matrix_checks = FALSE, weights = w, anneal = FALSE, sigma2 = sp$base$sigma2, widen_bounds = FALSE)))
  for (it in seq_len(iters)) {
    labs <- unique(lab); Fl <- f1(lab)[["F matrix"]]; if (!is.list(Fl)) Fl <- list(Fl)
    loss <- sapply(Fl, function(F) { F <- as.matrix(F); C <- ev(F, collect = TRUE)$C
      rowSums(sweep(prep$S_norm - C %*% F, 2, w, "*")^2) })
    new <- labs[max.col(-loss, ties.method = "first")]
    if (any(table(factor(new, labs)) < min_n) || all(new == lab)) break
    lab <- new
  }
  lab
}
# Held-out pigment loss of partitions defined by features (k-means, k = 1..kmax).
# Test samples are assigned by nearest training centre, so the assignment never
# looks at how well each ratio matrix fits them.
cv_features <- function(S, Fmat, X, kmax = 3, folds = 5, min_n = 25, block = NULL, seed = 1) {
  prep <- phytoclass:::sa_new_prepare(S, Fmat, FALSE, NULL); w <- phytoclass:::sa_new_weights(prep, 30, 1)
  n <- nrow(S); set.seed(seed)
  if (is.null(block)) block <- seq_len(n)
  ub <- unique(block); fold <- sample(rep_len(seq_len(folds), length(ub)))[match(block, ub)]
  X <- as.matrix(X)
  loss <- matrix(NA_real_, n, kmax)
  for (f in seq_len(folds)) {
    tr <- fold != f; te <- !tr
    mu <- colMeans(X[tr, , drop = FALSE]); s <- apply(X[tr, , drop = FALSE], 2, sd); s[!is.finite(s) | s == 0] <- 1
    Z <- sweep(sweep(X, 2, mu), 2, s, "/")
    ev <- phytoclass:::pigment_evaluator(prep$S_norm[te, , drop = FALSE], w, "varpro", sum(te))
    for (k in seq_len(kmax)) {
      lab_tr <- if (k == 1) rep(1L, sum(tr)) else kmeans(Z[tr, , drop = FALSE], k, nstart = 20)$cluster
      if (k > 1 && min(table(lab_tr)) < min_n * (folds - 1) / folds) next
      fit <- suppressMessages(suppressWarnings(phytoclass:::fit_pigments_prior(prep$S_norm[tr, , drop = FALSE], prep$Fmat, NULL,
               clusters = lab_tr, do_matrix_checks = FALSE, weights = w, anneal = FALSE, widen_bounds = FALSE)))
      Fl <- fit[["F matrix"]]; if (!is.list(Fl)) Fl <- list(Fl); labs <- unique(lab_tr)
      centres <- do.call(rbind, lapply(labs, function(l) colMeans(Z[tr, , drop = FALSE][lab_tr == l, , drop = FALSE])))
      if (k == 1) a <- rep(1L, sum(te)) else {
        d2 <- sapply(seq_along(labs), function(i) rowSums(sweep(Z[te, , drop = FALSE], 2, centres[i, ])^2)); a <- max.col(-d2) }
      L <- sapply(Fl, function(F) { F <- as.matrix(F); C <- ev(F, collect = TRUE)$C
        rowSums(sweep(prep$S_norm[te, , drop = FALSE] - C %*% F, 2, w, "*")^2) })
      L <- matrix(L, sum(te)); loss[te, k] <- L[cbind(seq_len(sum(te)), a)]
    }
  }
  tot <- colSums(loss); se <- apply(loss - loss[, 1], 2, function(x) sd(x) * sqrt(length(x)))
  list(loss = tot, se = se, k = { ok <- which(is.finite(tot)); best <- ok[which.min(tot[ok])]
    # one-standard-error rule: the fewest clusters within one se of the best
    min(ok[tot[ok] <= tot[best] + se[best]]) })
}
