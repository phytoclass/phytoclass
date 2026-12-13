# Marker-ratio clustering with a held-out test (exploratory; not part of the package).
# k-means on log ratios between marker pigments only one group has; a split is kept
# only if its ratio matrices predict held-out samples better than one matrix by more
# than min_se standard errors. Needs phytoclass >= 3.0.0.9010 internals.
cluster_markers <- function(S, Fmat = NULL, kmax = 3L, min_n = 25L, folds = 5L, block = NULL,
                            min_detect = 0.8, detection_limit = 0, min_se = 2,
                            do_matrix_checks = TRUE, weight.upper.bound = 30, tchla_weight = 1,
                            seed = 1L) {
  prep <- phytoclass:::sa_new_prepare(S, Fmat, do_matrix_checks, NULL, detection_limit)
  n <- nrow(prep$S)
  one <- function(msg, markers = list(), features = NULL, test = NULL) {
    if (!is.null(msg)) message(msg)
    list(labels = rep(1L, n), k = 1L, test = test, features = features, markers = markers)
  }
  X <- marker_log_ratios(prep$S, prep$Fmat, min_detect, detection_limit)
  if (is.null(X))
    return(one(paste0("No group has two marker pigments of its own detected in at least ",
                      round(100 * min_detect), "% of samples; one cluster.")))
  markers <- attr(X, "markers")
  if (n < 2L * min_n) return(one("Too few samples for two clusters of min_n; one cluster.", markers, X))
  w <- phytoclass:::sa_new_weights(prep, weight.upper.bound, tchla_weight)
  if (is.null(block)) block <- seq_len(n)
  if (length(block) != n) stop("block needs one value per row of S.")
  ub <- unique(block)
  folds <- min(as.integer(folds), length(ub))
  if (folds < 2L) stop("Need at least two blocks for cross-validation.")
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  set.seed(seed)
  fold <- sample(rep_len(seq_len(folds), length(ub)))[match(block, ub)]
  kmax <- max(1L, min(as.integer(kmax), n %/% min_n))
  loss <- matrix(NA_real_, n, kmax)
  for (f in seq_len(folds)) {
    tr <- fold != f
    te <- !tr
    mu <- colMeans(X[tr, , drop = FALSE])
    s <- apply(X[tr, , drop = FALSE], 2L, stats::sd)
    s[!is.finite(s) | s == 0] <- 1
    Z <- sweep(sweep(X, 2L, mu), 2L, s, "/")
    ev <- phytoclass:::pigment_evaluator(prep$S_norm[te, , drop = FALSE], w, "varpro", sum(te))
    for (k in seq_len(kmax)) {
      if (k > 1L && all(is.na(loss[, k])) && f > 1L) next   # failed in an earlier fold
      if (k == 1L) {
        lab <- rep(1L, sum(tr))
      } else {
        lab <- stats::kmeans(Z[tr, , drop = FALSE], k, nstart = 20L)$cluster
        if (min(tabulate(lab, k)) < min_n * (folds - 1) / folds) {
          loss[, k] <- NA_real_
          next
        }
      }
      fit <- suppressMessages(suppressWarnings(phytoclass:::fit_pigments_prior(
        prep$S_norm[tr, , drop = FALSE], prep$Fmat, NULL, clusters = lab, do_matrix_checks = FALSE,
        weights = w, anneal = FALSE, widen_bounds = FALSE)))
      Fl <- fit[["F matrix"]]
      if (!is.list(Fl)) Fl <- list(Fl)
      labs <- unique(lab)
      a <- if (k == 1L) rep(1L, sum(te)) else {
        centres <- do.call(rbind, lapply(labs, function(l)
          colMeans(Z[tr, , drop = FALSE][lab == l, , drop = FALSE])))
        d2 <- vapply(seq_along(labs), function(i)
          rowSums(sweep(Z[te, , drop = FALSE], 2L, centres[i, ])^2), numeric(sum(te)))
        max.col(-matrix(d2, sum(te)), ties.method = "first")
      }
      L <- vapply(Fl, function(F) {
        F <- as.matrix(F)
        C <- ev(F, collect = TRUE)$C
        rowSums(sweep(prep$S_norm[te, , drop = FALSE] - C %*% F, 2L, w, "*")^2)
      }, numeric(sum(te)))
      L <- matrix(L, sum(te))
      loss[te, k] <- L[cbind(seq_len(sum(te)), a)]
    }
  }
  for (k in seq_len(kmax)) if (k > 1L && anyNA(loss[, k])) loss[, k] <- NA_real_
  total <- colSums(loss)
  gain <- total[1] - total
  se <- vapply(seq_len(kmax), function(k) {
    if (k == 1L || anyNA(loss[, k])) return(NA_real_)
    stats::sd(loss[, 1] - loss[, k]) * sqrt(n)
  }, numeric(1))
  ok <- which(seq_len(kmax) > 1L & is.finite(gain) & is.finite(se) & gain > min_se * se)
  k <- if (length(ok)) ok[which.max(gain[ok])] else 1L
  labels <- rep(1L, n)
  if (k > 1L) {
    set.seed(seed)
    labels <- stats::kmeans(scale(X), k, nstart = 20L)$cluster
    if (min(tabulate(labels, k)) < min_n) {
      k <- 1L
      labels <- rep(1L, n)
    }
  }
  test <- data.frame(k = seq_len(kmax), heldout_loss = total, gain = gain, gain_se = se,
                     chosen = seq_len(kmax) == k)
  message(if (k == 1L) "One cluster: no split predicted held-out samples clearly better."
          else sprintf("%d clusters (held-out gain %.3g, %.1f standard errors).", k, gain[k], gain[k] / se[k]))
  list(labels = labels, k = k, test = test, features = X, markers = markers)
}

# Log ratios between marker pigments that only one group has, for groups with
# at least two such markers detected in min_detect of samples. Samples where a
# marker is not detected get the median log ratio. NULL when there are none.
marker_log_ratios <- function(S, Fmat, min_detect = 0.8, detection_limit = 0) {
  S <- as.matrix(S)
  Fmat <- as.matrix(Fmat)
  pig <- setdiff(intersect(colnames(Fmat), colnames(S)), c("Tchla", "tchla"))
  dl <- function(p) if (!is.null(names(detection_limit))) {
    if (p %in% names(detection_limit)) detection_limit[[p]] else 0
  } else detection_limit[1]
  detected <- vapply(pig, function(p) mean(is.finite(S[, p]) & S[, p] > dl(p)), numeric(1))
  only <- pig[colSums(Fmat[, pig, drop = FALSE] > 0) == 1L]
  feats <- list()
  markers <- list()
  for (g in rownames(Fmat)) {
    own <- only[Fmat[g, only] > 0 & detected[only] >= min_detect]
    if (length(own) < 2L) next
    ref <- own[which.max(detected[own] + colMeans(S[, own, drop = FALSE]) / max(S[, own]))]
    markers[[g]] <- own
    for (p in setdiff(own, ref)) {
      ok <- S[, p] > dl(p) & S[, ref] > dl(ref)
      x <- rep(NA_real_, nrow(S))
      x[ok] <- log(S[ok, p] / S[ok, ref])
      x[!ok] <- stats::median(x[ok])
      feats[[paste0(p, "/", ref)]] <- x
    }
  }
  if (!length(feats)) return(NULL)
  X <- do.call(cbind, feats)
  rownames(X) <- rownames(S)
  attr(X, "markers") <- markers
  X
}
