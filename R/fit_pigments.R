#' Fit a bounded shared pigment-ratio matrix in concentration units
#'
#' Fits nonnegative class concentrations and one shared bounded ratio matrix by
#' minimizing half the sum of squared, weighted concentration residuals.
#' Measured chlorophyll enters as an observation. Class concentrations need not
#' sum exactly to measured chlorophyll.
#'
#' The CPU solver (varpro) fits C in chunks using RcppML, checks NNLS optimality
#' and falls back to an active-set solve on affected samples. L-BFGS-B updates
#' the free pigment ratios using the gradient of the profiled loss. The gpu
#' solver uses the same profiled objective on an NVIDIA GPU through CuPy: every
#' sample shares one Gram matrix, so the inner NNLS is solved exactly for all
#' samples by evaluating each class support with one matrix product. It needs
#' reticulate and a Python environment with numpy, scipy and cupy. Set
#' \code{options(phytoclass.gpu_device = "cpu")} to run it with NumPy, and
#' \code{options(phytoclass.gpu_dtype = "float32")} for consumer GPUs with slow
#' double precision. It supports up to 14 classes. The cunls solver jointly
#' optimizes C and F in single precision with bounded Levenberg-Marquardt in
#' cuNLS. Outputs and losses are evaluated in R in double precision. All are
#' local solvers; agreement across starts is a diagnostic. These fits use
#' concentrations as supplied; \code{simulated_annealing_old()} and
#' \code{simulated_annealing()} first normalise each sample to unit sum.
#'
#' @param S Nonnegative numeric concentrations, samples by named pigments.
#'   Missing or censored values require preprocessing. Unused sample columns are
#'   ignored.
#' @param Fmat Class by pigment occurrence matrix; positive entries select
#'   ratios. If omitted, the built-in DV panel Fp is used when S contains DV
#'   chlorophyll. The initial ratios come from the bounds, not the magnitude of
#'   the entries.
#' @param user_defined_min_max Optional table in the format of \code{min_max}.
#'   Every retained positive entry, including reference chlorophyll, needs
#'   bounds. Every class needs at least one fixed positive reference coefficient.
#' @param do_matrix_checks Run the original package panel selection. Defaults to
#'   TRUE for the implicit default panel and FALSE for an explicitly supplied
#'   panel.
#' @param method Solver: \code{"varpro"} (CPU), \code{"gpu"} (CuPy) or
#'   \code{"cunls"}.
#' @param weights Positive residual multipliers. Defaults to the
#'   \code{Bounded_weights()} formula applied to the concentrations as supplied:
#'   inverse pigment means capped at 30, with Tchla at 1. Supply the same vector
#'   when fitting a subsample and applying the ratios to a larger dataset, or
#'   inverse standard deviations for a precision-weighted fit. A named vector is
#'   matched to the retained pigments.
#' @param n_starts Number of starts, first at the midpoint and others uniform
#'   within bounds. For fixed ratios only one fit is necessary.
#' @param seed Seed for randomized starts. An integer preserves the caller's RNG
#'   state; NULL uses the current random stream.
#' @param maxit Maximum solver iterations per start.
#' @param chunk_size Number of samples per inner solve. Defaults to 4096 for
#'   varpro and 262144 for gpu when not supplied. The cunls joint fit uses device
#'   memory for the entire graph and ignores chunk_size.
#' @param total_includes_dv TRUE for measured total Chl a including DV Chl a.
#'   When both Tchla and Dvchla (or dvchl or dv_chla) are present, this sets the
#'   Tchla ratio to one in classes with fixed unit DV ratio. FALSE uses exactly
#'   the provided mask and bounds, e.g. Fp with a separate non-DV Chl a channel.
#'   These columns are matched without regard to case.
#' @return A list with F matrix and Class abundances in original concentration
#'   units, Error (observed minus predicted), unweighted RMSE and pigment-wise
#'   MAE, objective (weighted half-SSE), weights, method, starts (loss and status
#'   of each start), best_start, and converged. The lowest feasible finite loss
#'   is returned, with a warning if its solver did not converge.
#' @examples
#' \dontrun{
#' fit <- fit_pigments(Sm)
#' fit$starts
#' fit[["Class abundances"]]
#' }
#' @export
fit_pigments <- function(S, Fmat = phytoclass::Fm, user_defined_min_max = NULL,
                         do_matrix_checks = missing(Fmat), method = c("varpro", "gpu", "cunls"),
                         weights = NULL, n_starts = 4L, seed = 1L, maxit = 500L,
                         chunk_size = 4096L, total_includes_dv = TRUE) {
  # Evaluate the default before forcing Fmat.
  check <- do_matrix_checks
  method <- match.arg(method)
  for (x in list(n_starts, maxit, chunk_size)) {
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
        x < 1 || x > .Machine$integer.max || x != floor(x))
      stop("n_starts, maxit and chunk_size must be positive integers.")
  }
  panel <- pigment_panel(S, Fmat, missing(Fmat), user_defined_min_max, check,
                         total_includes_dv, weights)
  S <- panel$S; Fmat <- panel$Fmat; lower <- panel$lower; upper <- panel$upper
  weights <- panel$weights
  free <- which(upper > lower)
  starts <- matrix(0.5, length(free), if (length(free)) n_starts else 1L)
  if (ncol(starts) > 1L) {
    if (!is.null(seed)) {
      had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
      if (had_seed) saved_seed <- get(".Random.seed", .GlobalEnv)
      on.exit(if (had_seed) assign(".Random.seed", saved_seed, .GlobalEnv)
              else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
                rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
      set.seed(seed)
    }
    starts[, -1L] <- stats::runif(length(free) * (ncol(starts) - 1L))
  }
  best <- NULL
  runs <- vector("list", ncol(starts))
  for (i in seq_len(ncol(starts))) {
    f <- lower
    f[free] <- lower[free] + starts[, i] * (upper[free] - lower[free])
    fit <- tryCatch(
      switch(method,
             varpro = pigment_varpro(S, weights, lower, upper, f, maxit, chunk_size),
             gpu = pigment_cupy(S, weights, lower, upper, f, maxit,
                                if (missing(chunk_size)) 262144L else chunk_size),
             cunls = pigment_gpu(S, weights, lower, upper, f, maxit)),
      error = function(e) list(loss = Inf, converged = FALSE, message = conditionMessage(e)))
    runs[[i]] <- data.frame(start = i, loss = fit$loss, converged = fit$converged,
                            message = fit$message, stringsAsFactors = FALSE)
    if (is.finite(fit$loss) && (is.null(best) || fit$loss < best$loss)) {
      best <- fit
      best_start <- i
    }
  }
  runs <- do.call(rbind, runs)
  if (is.null(best)) stop("No usable fit: ", paste(unique(runs$message), collapse = "; "))
  if (!best$converged) warning("Best fit reached a stopping limit: ", best$message)
  if (any(!is.finite(runs$loss))) warning("Some starts failed; see starts$message.")
  dimnames(best$F) <- dimnames(Fmat)
  dimnames(best$C) <- list(rownames(S), rownames(Fmat))
  error <- S - best$C %*% best$F
  list("F matrix" = best$F, "Class abundances" = best$C, Error = error,
       RMSE = sqrt(mean(error^2)), MAE = colMeans(abs(error)),
       objective = sum(sweep(error, 2L, weights, "*")^2) / 2,
       weights = weights, method = method, starts = runs, best_start = best_start,
       converged = best$converged)
}

# Shared input checks, panel selection, ratio bounds and default weights.
pigment_panel <- function(S, Fmat, fmat_missing, user_defined_min_max, check,
                          total_includes_dv, weights) {
  if (!is.logical(total_includes_dv) || length(total_includes_dv) != 1L ||
      is.na(total_includes_dv)) stop("total_includes_dv must be TRUE or FALSE.")
  if (is.data.frame(S)) S <- S[, !vapply(S, is.character, logical(1)), drop = FALSE]
  S <- as.matrix(S)
  dv_names <- c("dvchl", "dvchla", "dv_chla")
  if (fmat_missing && any(tolower(colnames(S)) %in% dv_names)) {
    Fmat <- phytoclass::Fp
    dv_columns <- which(tolower(colnames(S)) %in% dv_names)
    if (length(dv_columns) != 1L) stop("Ambiguous DV chlorophyll columns.")
    colnames(S)[dv_columns] <- "Dvchla"
  }
  Fmat <- as.matrix(Fmat)
  for (m in list(S, Fmat)) {
    if (!is.numeric(m) || !nrow(m) || !ncol(m) || any(!is.finite(m)) ||
        any(m < 0) || is.null(colnames(m)) || anyNA(colnames(m)) ||
        any(!nzchar(colnames(m))) || anyDuplicated(colnames(m)))
      stop("Provide finite, nonnegative matrices with unique pigment names.")
  }
  if (is.null(rownames(Fmat)) || anyNA(rownames(Fmat)) ||
      any(!nzchar(rownames(Fmat))) || anyDuplicated(rownames(Fmat)))
    stop("Fmat needs unique class names.")
  if (!is.logical(check) || length(check) != 1L || is.na(check))
    stop("do_matrix_checks must be TRUE or FALSE.")
  if (check) {
    panel <- Matrix_checks(S, Fmat)
    S <- panel$Snew
    Fmat <- panel$Fnew
  }
  pigments <- colnames(Fmat)
  if (!all(pigments %in% colnames(S))) stop("S is missing pigments in Fmat.")
  S <- S[, pigments, drop = FALSE]
  if (!nrow(Fmat) || !length(pigments)) stop("Empty pigment panel.")
  tab <- if (is.null(user_defined_min_max)) phytoclass::min_max else user_defined_min_max
  if (NCOL(tab) < 4L || anyDuplicated(as.data.frame(tab)[, 1:2]))
    stop("The bounds table needs four columns and unique class/pigment pairs.")
  lower <- upper <- 0 * Fmat
  active <- Fmat > 0
  if (!any(active) || any(rowSums(active) == 0)) stop("Each class needs a pigment.")
  limits <- Default_min_max(as.data.frame(tab), Fmat)
  lower[active] <- limits[[1]]
  upper[active] <- limits[[2]]
  if (any(!is.finite(lower)) || any(!is.finite(upper)) ||
      any(lower < 0 | upper < lower)) stop("Invalid pigment ratio bounds.")
  # Fp encodes a separate non-DV chlorophyll channel. For measured total
  # chlorophyll, a unit of DV class chlorophyll contributes one unit to Tchla.
  dv <- which(tolower(pigments) %in% c("dvchl", "dvchla", "dv_chla"))
  total <- which(tolower(pigments) == "tchla")
  if (length(dv) > 1 || length(total) > 1) stop("Ambiguous chlorophyll columns.")
  if (length(dv) && length(total) && total_includes_dv) {
    carriers <- lower[, dv] == 1 & upper[, dv] == 1
    lower[carriers, total] <- upper[carriers, total] <- 1
  }
  if (any(rowSums(lower == upper & lower > 0) == 0))
    stop("Each class needs a fixed positive reference ratio to define its scale.")
  if (is.null(weights)) {
    # Bounded_weights() formula on the data as supplied: inverse column means capped at
    # 30, with the chlorophyll reference column at 1.
    weights <- pmin(1 / colMeans(S), 30)
    reference <- which(tolower(pigments) == "tchla")
    weights[if (length(reference)) reference else length(weights)] <- 1
    weights <- unname(weights)
  }
  if (!is.null(names(weights))) {
    if (anyDuplicated(names(weights)) || !all(pigments %in% names(weights)))
      stop("Named weights must cover each retained pigment.")
    weights <- weights[pigments]
  }
  if (!is.numeric(weights) || length(weights) != length(pigments) ||
      any(!is.finite(weights) | weights <= 0)) stop("Invalid residual weights.")
  names(weights) <- pigments
  list(S = S, Fmat = Fmat, lower = lower, upper = upper, weights = weights)
}
