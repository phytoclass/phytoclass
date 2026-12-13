#' How much abundance can move between classes without changing the fit
#'
#' For every pair of classes, the largest share of one class (the donor) that
#' can be reassigned to another (the receiver) while every fitted pigment
#' concentration stays exactly the same and every ratio stays within the
#' bounds used. With \eqn{C_r' = C_r + \alpha C_d}, \eqn{C_d' = (1 - \alpha)
#' C_d} and \eqn{F_d' = (F_d - \alpha F_r) / (1 - \alpha)}, the product
#' \eqn{CF} is unchanged, so the pigments alone cannot tell the two solutions
#' apart; only the prior on the ratios can. This needs every pigment of the
#' receiver to be in the donor, and the donor's fixed ratios (e.g. Tchla) to
#' equal the receiver's.
#'
#' The transfer is one exact direction of ambiguity, so the shares are a lower
#' bound on how far the classes can trade off; the uncertainty draws
#' (\code{uncertainty$correlation}) show the combined effect of all directions
#' and of noise. A pair with a large share is best reported as a sum, with
#' \code{class_groups} in \code{simulated_annealing()}.
#'
#' @param result A result of \code{simulated_annealing()}.
#' @param tol Tolerance for comparing fixed ratios.
#' @return A list with \code{share}, a classes-by-classes matrix (rows
#'   receivers, columns donors; one per cluster with clusters) of the largest
#'   share of the donor's abundance that can move, and \code{pairs}, a data
#'   frame of the pairs that can trade: \code{max_share}, and the median and
#'   largest amount that can move as a percentage of each sample's Tchla
#'   (\code{median_points}, \code{max_points}), plus the median correlation of
#'   the two classes across the uncertainty draws when available.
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
  C <- as.matrix(result[["Class abundances"]])
  clusters <- result$clusters
  if (is.null(clusters)) clusters <- rep(1L, nrow(C))
  labels <- unique(clusters)
  if (length(labels) != length(Fs)) stop("result has ", length(Fs), " ratio matrices but ",
                                         length(labels), " clusters.")
  b <- result$bounds
  classes <- rownames(Fs[[1]])
  k <- length(classes)
  share <- lapply(Fs, function(F) {
    F <- as.matrix(F)
    L <- U <- F
    free <- matrix(FALSE, nrow(F), ncol(F))
    if (!is.null(b) && nrow(b)) {
      idx <- cbind(match(b$class, rownames(F)), match(b$pigment, colnames(F)))
      idx <- idx[stats::complete.cases(idx), , drop = FALSE]
      L[idx] <- pmin(b$min_used, F[idx])
      U[idx] <- pmax(b$max_used, F[idx])
      free[idx] <- TRUE
    }
    A <- matrix(0, k, k, dimnames = list(receiver = classes, donor = classes))
    for (r in seq_len(k)) for (d in seq_len(k)) if (r != d)
      A[r, d] <- transfer_limit(F[r, ], F[d, ], L[d, ], U[d, ], free[d, ], tol)
    A
  })
  names(share) <- as.character(labels)
  total <- rowSums(C)
  total[total <= 0] <- NA_real_
  cluster_of <- match(clusters, labels)
  pairs <- NULL
  for (r in seq_len(k)) for (d in seq_len(k)) {
    if (r == d) next
    alpha <- vapply(share, function(A) A[r, d], numeric(1))
    if (all(alpha <= 0)) next
    moved <- alpha[cluster_of] * C[, d] / total * 100
    pairs <- rbind(pairs, data.frame(receiver = classes[r], donor = classes[d],
                                     max_share = max(alpha),
                                     median_points = stats::median(moved, na.rm = TRUE),
                                     max_points = max(moved, na.rm = TRUE),
                                     stringsAsFactors = FALSE))
  }
  if (is.null(pairs)) {
    pairs <- data.frame(receiver = character(0), donor = character(0), max_share = numeric(0),
                        median_points = numeric(0), max_points = numeric(0))
  } else {
    pairs <- pairs[order(-pairs$median_points), , drop = FALSE]
    rownames(pairs) <- NULL
  }
  corr <- result$uncertainty$correlation
  if (!is.null(corr))
    pairs$draw_correlation <- if (nrow(pairs)) corr[cbind(pairs$receiver, pairs$donor)] else numeric(0)
  list(share = if (length(share) == 1L) share[[1]] else share, pairs = pairs)
}

# Largest alpha in [0, 1] keeping the donor's new ratios
# (f_d - alpha f_r) / (1 - alpha) within [lower, upper] on free entries and
# unchanged on fixed entries.
transfer_limit <- function(fr, fd, lower, upper, free, tol) {
  fixed <- !free
  if (any(fixed & abs(fr - fd) > tol * pmax(1, abs(fd)))) return(0)
  alpha <- 1
  lo <- free & fr > lower
  if (any(lo)) alpha <- min(alpha, pmax(fd[lo] - lower[lo], 0) / (fr[lo] - lower[lo]))
  hi <- free & fr < upper
  if (any(hi)) alpha <- min(alpha, pmax(upper[hi] - fd[hi], 0) / (upper[hi] - fr[hi]))
  max(0, min(alpha, 1))
}

# Warn about pairs of classes that can trade a large part of their abundance
# without changing the fit.
identifiability_warning <- function(pairs, threshold) {
  if (is.null(pairs) || !nrow(pairs) || !is.finite(threshold)) return(invisible(NULL))
  bad <- pairs[pairs$median_points >= threshold, , drop = FALSE]
  if (!nrow(bad)) return(invisible(NULL))
  key <- apply(bad[, c("receiver", "donor")], 1L, function(x) paste(sort(x), collapse = "\r"))
  bad <- bad[!duplicated(key), , drop = FALSE]
  text <- sprintf("%s and %s (up to %.0f%% of %s, a median %.0f%% of Tchla, can be reassigned to %s with an identical fit)",
                  bad$donor, bad$receiver, 100 * bad$max_share, bad$donor, bad$median_points,
                  bad$receiver)
  warning("These classes cannot be separated reliably with these pigments and ratio bounds: ",
          paste(text, collapse = "; "), ". Their individual abundances are set mainly by the ",
          "prior on the ratios; consider reporting their sum (class_groups) and see trade_limits().",
          call. = FALSE)
}
