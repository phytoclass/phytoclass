#' Cluster samples by the ratios between a group's own marker pigments
#'
#' When a group has two or more marker pigments that no other group in
#' \code{Fmat} has (in \code{Fm}, 19'-hexanoyloxyfucoxanthin and the Chl
#' c2-MGDGs of haptophytes), the ratio between them does not depend on how
#' abundant the group is: it reflects the group's pigment ratios alone. Samples
#' are clustered (k-means) on the log ratios between such markers, and a split
#' is kept only if ratio matrices fitted to the clusters predict held-out
#' samples better than one matrix for all samples. One cluster is the default
#' outcome.
#'
#' Held-out samples are assigned to the nearest cluster centre in marker-ratio
#' space, so the test never asks which ratio matrix fits them best (which
#' favours splits even when the ratios are the same everywhere). A split is
#' kept when its held-out loss is lower than one cluster's by more than
#' \code{min_se} standard errors (computed over samples); of the splits that
#' pass, the one with the largest gain is used.
#'
#' The approach needs marker pigments that come from one group only, are
#' detected in most samples, and whose ratio changes with the group's
#' physiology. In simulations where these held, it recovered two regimes in
#' 4 of 6 datasets; where the markers were often near the detection limit it
#' rarely helped. Clustering on pigment composition (\code{Cluster()}) groups
#' similar communities rather than similar ratios, and was less accurate than no
#' clustering in most simulations (see \code{inst/SOLVERS.md}).
#'
#' @param S Sample data, as for \code{simulated_annealing()}.
#' @param Fmat Pigment matrix (default as in \code{simulated_annealing()}).
#' @param kmax Largest number of clusters tried.
#' @param min_n Smallest cluster allowed (samples).
#' @param folds Number of cross-validation folds.
#' @param block Optional grouping of samples (e.g. station or cruise) kept
#'   together in one fold, so that held-out samples are not near-copies of
#'   training samples.
#' @param min_detect Fraction of samples in which a marker must be detected
#'   (above \code{detection_limit}) to be used.
#' @param detection_limit Detection limit, one number or a named vector by pigment.
#' @param min_se Gain in held-out loss, in standard errors, needed to keep a split.
#' @param do_matrix_checks Run \code{Matrix_checks()} first, as in
#'   \code{simulated_annealing()}.
#' @param weight.upper.bound,tchla_weight Pigment weights, as in
#'   \code{simulated_annealing()}.
#' @param seed Random seed for folds and k-means.
#' @return A list with \code{labels} (one per row of \code{S}, for the
#'   \code{clusters} argument of \code{simulated_annealing()}), \code{k},
#'   \code{test} (held-out loss, gain over one cluster and its standard error
#'   for each k), \code{features} (the marker log ratios) and
#'   \code{markers} (the pigments used, by group). With no usable markers, one
#'   cluster and a message.
#' @export
#' @examples
#' \donttest{
#' z <- cluster_markers(Sp, kmax = 2, min_n = 8, folds = 4)
#' z$test
#' }
cluster_markers <- function(S, Fmat = NULL, kmax = 3L, min_n = 25L, folds = 5L, block = NULL,
                            min_detect = 0.8, detection_limit = 0, min_se = 2,
                            do_matrix_checks = TRUE, weight.upper.bound = 30, tchla_weight = 1,
                            seed = 1L) {
  prep <- sa_new_prepare(S, Fmat, do_matrix_checks, NULL, detection_limit)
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
  w <- sa_new_weights(prep, weight.upper.bound, tchla_weight)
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
    ev <- pigment_evaluator(prep$S_norm[te, , drop = FALSE], w, "varpro", sum(te))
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
      fit <- suppressMessages(suppressWarnings(fit_pigments_prior(
        prep$S_norm[tr, , drop = FALSE], prep$Fmat, NULL, clusters = lab, do_matrix_checks = FALSE,
        weights = w, anneal = FALSE, widen_bounds = FALSE)))
      Fl <- fit[["F matrix"]]
      if (!is.list(Fl)) Fl <- list(Fl)
      labs <- unique(lab)
      a <- if (k == 1L) rep(1L, sum(te)) else {
        centres <- t(vapply(labs, function(l) colMeans(Z[tr, , drop = FALSE][lab == l, , drop = FALSE]),
                            numeric(ncol(Z))))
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
