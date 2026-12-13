#' How much abundance can move between classes without changing the fit
#'
#' For every ordered pair of classes (a receiver and a donor), the range of
#' transfers \eqn{\alpha} for which
#' \deqn{C_r' = C_r + \alpha C_d,\quad C_d' = (1 - \alpha) C_d,\quad
#'   F_d' = (F_d - \alpha F_r) / (1 - \alpha)}
#' reproduces every fitted pigment exactly (\eqn{C'F' = CF}), keeps every
#' abundance non-negative and keeps every ratio of the donor within the bounds
#' used. Positive \eqn{\alpha} moves part of the donor to the receiver;
#' negative \eqn{\alpha} moves part of the receiver to the donor, whose ratios
#' become a blend of both. Along this whole range the pigments alone cannot
#' tell the solutions apart; only the prior on the ratios can. The transfer
#' needs every pigment of the receiver to be in the donor and the donor's fixed
#' ratios (e.g. Tchla) to equal the receiver's. Swapping receiver and donor is a
#' different direction (it changes the other class's ratios), so both are
#' listed.
#'
#' The range is a lower bound on the structural ambiguity (other directions,
#' and transfers among three or more classes, may add to it) and is not a
#' probability interval: every solution in it fits equally well. Covering both
#' directions from the fitted solution, it does not depend on where in the
#' range the fit happened to land.
#'
#' @param result A result of \code{simulated_annealing()}.
#' @param tol Tolerance for comparing fixed ratios.
#' @return A list with \code{range}, per cluster, the lower and upper limits of
#'   \eqn{\alpha} (matrices, rows receivers and columns donors); \code{pairs},
#'   a data frame of the pairs that can trade, with \code{min_shift} and
#'   \code{max_shift} (the limits of \eqn{\alpha}, as fractions of the donor's
#'   abundance), \code{median_points} and \code{max_points} (the width of the
#'   feasible range as a percentage of each sample's Tchla), the median
#'   contribution of the donor and the receiver at the two ends of the range
#'   and now (percent of Tchla: \code{donor_low}, \code{donor_now},
#'   \code{donor_high}, \code{receiver_low}, \code{receiver_now},
#'   \code{receiver_high}), with clusters \code{worst_cluster} and
#'   \code{worst_cluster_points} (the cluster with the widest median range),
#'   and the correlation of the two classes across the uncertainty draws
#'   (mean over samples) when available; and \code{by_cluster}, the same limits and median
#'   width per cluster.
#' @export
#'
#' @examples
#' \dontrun{
#' res <- simulated_annealing(Sp)
#' trade_limits(res)$pairs
#' }
trade_limits <- function(result, tol = 1e-9) {
  Fs <- result[["F matrix"]]
  if (!is.list(Fs)) Fs <- list(Fs)
  classes <- rownames(as.matrix(if (is.list(Fs)) Fs[[1]] else Fs))
  C <- as.matrix(result[["Class abundances"]])[, classes, drop = FALSE]
  clusters <- result$clusters
  if (is.null(clusters)) clusters <- rep(1L, nrow(C))
  labels <- unique(clusters)
  if (length(labels) != length(Fs)) stop("result has ", length(Fs), " ratio matrices but ",
                                         length(labels), " clusters.")
  b <- result$bounds
  classes <- rownames(Fs[[1]])
  k <- length(classes)
  cluster_of <- match(clusters, labels)
  limits <- lapply(seq_along(Fs), function(ci) {
    F <- as.matrix(Fs[[ci]])
    L <- U <- F
    free <- matrix(FALSE, nrow(F), ncol(F))
    if (!is.null(b) && nrow(b)) {
      idx <- cbind(match(b$class, rownames(F)), match(b$pigment, colnames(F)))
      ok <- stats::complete.cases(idx)
      idx <- idx[ok, , drop = FALSE]
      L[idx] <- pmin(b$min_used[ok], F[idx])
      U[idx] <- pmax(b$max_used[ok], F[idx])
      free[idx] <- TRUE
    }
    Cc <- C[cluster_of == ci, , drop = FALSE]
    lower <- upper <- matrix(0, k, k, dimnames = list(receiver = classes, donor = classes))
    for (r in seq_len(k)) for (d in seq_len(k)) if (r != d) {
      a <- transfer_range(F[r, ], F[d, ], L[d, ], U[d, ], free[d, ], Cc[, r], Cc[, d], tol)
      lower[r, d] <- a[1]
      upper[r, d] <- a[2]
    }
    list(lower = lower, upper = upper)
  })
  names(limits) <- as.character(labels)
  total <- rowSums(C)
  total[total <= 0] <- NA_real_
  pct <- function(x) stats::median(x / total * 100, na.rm = TRUE)
  pairs <- NULL
  by_cluster <- NULL
  for (r in seq_len(k)) for (d in seq_len(k)) {
    if (r == d) next
    lo <- vapply(limits, function(x) x$lower[r, d], numeric(1))
    hi <- vapply(limits, function(x) x$upper[r, d], numeric(1))
    if (all(hi - lo <= 0)) next
    a_lo <- lo[cluster_of]
    a_hi <- hi[cluster_of]
    span <- (a_hi - a_lo) * C[, d] / total * 100
    by <- data.frame(cluster = labels, receiver = classes[r], donor = classes[d],
                     min_shift = lo, max_shift = hi,
                     median_points = vapply(seq_along(labels), function(ci)
                       stats::median(span[cluster_of == ci], na.rm = TRUE), numeric(1)),
                     stringsAsFactors = FALSE)
    by_cluster <- rbind(by_cluster, by)
    row <- data.frame(receiver = classes[r], donor = classes[d],
                      min_shift = min(lo), max_shift = max(hi),
                      median_points = stats::median(span, na.rm = TRUE),
                      max_points = max(span, na.rm = TRUE),
                      donor_low = pct((1 - a_hi) * C[, d]), donor_now = pct(C[, d]),
                      donor_high = pct((1 - a_lo) * C[, d]),
                      receiver_low = pct(C[, r] + a_lo * C[, d]), receiver_now = pct(C[, r]),
                      receiver_high = pct(C[, r] + a_hi * C[, d]),
                      stringsAsFactors = FALSE)
    if (length(labels) > 1L) {
      worst <- which.max(by$median_points)
      row$worst_cluster <- as.character(labels[worst])
      row$worst_cluster_points <- by$median_points[worst]
    }
    pairs <- rbind(pairs, row)
  }
  if (is.null(pairs)) {
    pairs <- data.frame(receiver = character(0), donor = character(0), min_shift = numeric(0),
                        max_shift = numeric(0), median_points = numeric(0), max_points = numeric(0))
  } else {
    pairs <- pairs[order(-pairs$median_points), , drop = FALSE]
    rownames(pairs) <- NULL
    rownames(by_cluster) <- NULL
  }
  corr <- result$uncertainty$correlation
  if (!is.null(corr) && nrow(pairs))
    pairs$draw_correlation <- corr[cbind(pairs$receiver, pairs$donor)]
  list(range = if (length(limits) == 1L) limits[[1]] else limits, pairs = pairs,
       by_cluster = by_cluster)
}

# Feasible range of alpha for one receiver r and donor d: the donor's new
# ratios (f_d - alpha f_r) / (1 - alpha) stay within [lower, upper] on free
# entries and unchanged on fixed entries, alpha < 1 keeps the donor's
# abundance non-negative, and alpha >= -min(C_r / C_d) keeps the receiver's.
transfer_range <- function(fr, fd, lower, upper, free, cr, cd, tol) {
  if (any(!free & abs(fr - fd) > tol * pmax(1, abs(fd)))) return(c(0, 0))
  present <- cd > 0
  if (!any(present)) return(c(0, 0))
  lo <- -min(cr[present] / cd[present])
  hi <- 1
  # (f_d - lower) - alpha (f_r - lower) >= 0
  gl <- pmax(fd - lower, 0)
  sl <- fr - lower
  # (upper - f_d) - alpha (upper - f_r) >= 0
  gu <- pmax(upper - fd, 0)
  su <- upper - fr
  for (j in which(free)) {
    if (sl[j] > 0) hi <- min(hi, gl[j] / sl[j]) else if (sl[j] < 0) lo <- max(lo, gl[j] / sl[j])
    if (su[j] > 0) hi <- min(hi, gu[j] / su[j]) else if (su[j] < 0) lo <- max(lo, gu[j] / su[j])
  }
  c(min(lo, 0), max(hi, 0))
}

# Warn about pairs of classes whose abundance can trade over a wide range
# without changing the fit, judged on the worst cluster.
identifiability_warning <- function(pairs, threshold) {
  if (is.null(pairs) || !nrow(pairs) || !is.finite(threshold)) return(invisible(NULL))
  points <- if (!is.null(pairs$worst_cluster_points)) pairs$worst_cluster_points
            else pairs$median_points
  bad <- pairs[points >= threshold, , drop = FALSE]
  if (!nrow(bad)) return(invisible(NULL))
  key <- apply(bad[, c("receiver", "donor")], 1L, function(x) paste(sort(x), collapse = "\r"))
  bad <- bad[!duplicated(key), , drop = FALSE]
  where <- if (!is.null(bad$worst_cluster)) paste0(" in cluster ", bad$worst_cluster) else ""
  text <- sprintf("%s and %s%s (%s could be %.0f%% to %.0f%% of Tchla, median, with an identical fit; now %.0f%%)",
                  bad$donor, bad$receiver, where, bad$donor, bad$donor_low, bad$donor_high,
                  bad$donor_now)
  warning("These classes cannot be separated reliably with these pigments and ratio bounds: ",
          paste(text, collapse = "; "), ". Their individual abundances are set mainly by the ",
          "prior on the ratios; consider reporting their sum (class_groups) and see trade_limits().",
          call. = FALSE)
}
