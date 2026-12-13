#' Simulated annealing with variable projection and a data-calibrated prior
#'
#' The main phytoclass function from version 3.0.0.9000 (previously
#' \code{simulated_annealing_new()}, which remains as an alias). A drop-in
#' replacement for \code{simulated_annealing_old()} with the same data
#' preparation and output. Samples are normalised to unit row sum and weighted
#' with \code{Bounded_weights()}, as in \code{simulated_annealing_old()}, with Tchla
#' weighted by \code{tchla_weight} (default 1, as in \code{simulated_annealing_old()}). Pigment
#' ratios are then fitted by variable projection with a Gaussian prior on the
#' log ratios (\code{fit_pigments_prior()}): simulated annealing searches the
#' prior, scored by marginal likelihood (the overall width for one cluster, also
#' a centre for every ratio when clusters are pooled), and bounds that the fit
#' presses on are widened when that raises the marginal likelihood.
#' Class abundances are scaled so that each sample's classes sum to its Tchla.
#'
#' \code{RMSE} is computed as in \code{simulated_annealing_old()}: unweighted, on the
#' row-normalised data. It is dominated by Tchla, which makes up about half of
#' every normalised sample, so it mostly measures how closely the classes add up
#' to Tchla. \code{simulated_annealing_old()} searches the ratios to minimise this
#' RMSE, while its abundances (and this function's ratios and abundances) are
#' fitted to the weighted residuals, in which every pigment counts. This function
#' can therefore report a slightly higher \code{RMSE} than
#' \code{simulated_annealing_old()} while fitting the marker pigments much better.
#' \code{Weighted RMSE} is the error that was minimised, using \code{weights};
#' the same quantity for a \code{simulated_annealing_old()} result is
#' \code{sqrt(mean(sweep(as.matrix(old$Error), 2, res$weights, "*")^2))}. In
#' synthetic tests with known composition, \code{simulated_annealing_old()} gave the
#' lower \code{RMSE} on 8 of 8 datasets but the higher error in class fractions
#' on 7 of 8.
#'
#' @inheritParams simulated_annealing_old
#' @inheritParams fit_pigments_prior
#' @param niter Annealing iterations over the prior.
#' @param method \code{"varpro"} (CPU) or \code{"gpu"} (CuPy).
#' @param tchla_weight Residual weight on Tchla for \code{weighting = "bounded"}
#'   (default 1, as in \code{simulated_annealing_old()}). Larger values make the fit
#'   follow total chlorophyll more closely: a weight of 10 lowered the residual
#'   error on every pigment for \code{Sm}, but in synthetic tests with known
#'   composition a weight of 1 gave more accurate class fractions and better
#'   calibrated intervals.
#' @param weighting \code{"bounded"} (default): inverse-mean weights capped at
#'   \code{weight.upper.bound}, with Tchla at \code{tchla_weight}.
#'   \code{"estimate"}: each pigment's weight is set to the inverse of its
#'   residual standard deviation, estimated iteratively from the fit and shrunk
#'   towards the inverse-mean shape (\code{weight_prior_n} pseudo-samples), so
#'   that perfectly fitted markers cannot take unlimited weight.
#' @param weight_prior_n Pseudo-sample size of the shrinkage for
#'   \code{weighting = "estimate"}.
#' @param uncertainty,ndraws,level,uncertainty_method,abundance_noise Posterior intervals for the
#'   class abundances (see \code{fit_pigments_prior()}); each draw is scaled to
#'   the sample's Tchla, as the point estimate is. By default (\code{level =
#'   0.6827}) the lower and upper values span one standard deviation either
#'   side; use \code{level = 0.95} for 95% intervals.
#' @param cores Clusters fitted in parallel (see \code{fit_pigments_prior()}).
#' @param verbose Print the condition number and annealing progress.
#' @param step,check_converge Accepted for compatibility with
#'   \code{simulated_annealing_old()} and ignored.
#' @param alt_pro_name Optional extra spelling of the divinyl chlorophyll a
#'   column, which is then treated as DV chl a (Prochlorococcus).
#' @param curvature,class_groups,correlation,prior_sd See
#'   \code{fit_pigments_prior()}. With
#'   \code{class_groups}, \code{Group abundances} (and with
#'   \code{uncertainty = TRUE} its lower, upper and sd, computed within each
#'   draw) are returned as well.
#' @param identifiability_threshold Warn when the feasible range of a transfer
#'   between two classes with an identical fit (see \code{trade_limits()})
#'   spans a median of at least this many percent of Tchla, in any cluster.
#'   Inf turns the warning off.
#' @param test_absent Test whether small classes are supported by the data.
#'   Classes whose mean share of Tchla in a quick fit is below
#'   \code{absent_threshold} are tested in turn, smallest first, with the
#'   marginal-likelihood evidence of \code{compare_models()}; a class is
#'   flagged when the model without it has at least \code{absent_evidence} more
#'   log evidence. \code{absent_test} reports each test, split into the change
#'   in fit and the change in the complexity penalty
#'   (n/2 log p per class, where n is the number of samples and p of pigments;
#'   it dominates for small classes).
#'   \code{"warn"} (default) keeps flagged classes and warns that they may be
#'   absent or below what the inversion can resolve. \code{"remove"} removes
#'   them: their abundances are 0 and their lower, upper and sd NA, as the
#'   uncertainty of a removed class is not known. \code{"off"} skips the test.
#'   TRUE and FALSE are read as \code{"remove"} and \code{"off"}. A class is
#'   never flagged when a marker pigment of its own (no other class in
#'   \code{Fmat} has it, e.g. peridinin, alloxanthin, prasinoxanthin, 19'-hex)
#'   is above \code{detection_limit} in at least one sample, or when it carries
#'   DV chl a; such markers are also kept by \code{Matrix_checks()} even if
#'   they occur in 1% of samples or fewer.
#' @param absent_threshold,absent_evidence Controls for \code{test_absent}.
#' @param rare_marker,rare_marker_fraction A small class kept only because a
#'   marker of its own is detected in fewer than \code{rare_marker_fraction}
#'   (default 10%) of samples triggers a warning. \code{"keep"} (default) keeps
#'   it; \code{"test"} lets the evidence test decide, and warns either way.
#' @param detection_limit Concentration above which a pigment counts as
#'   detected, in the units of \code{S}: one number, or a named vector by
#'   pigment (pigments not named use 0). The default 0 treats any reported
#'   value as detected, as values below detection are normally reported as 0.
#' @param pigment_sd Known measurement uncertainty (standard deviation) of
#'   the pigments, propagated into the uncertainty draws: one number (relative
#'   uncertainty of every pigment, e.g. 0.05 for 5%), a named vector by
#'   pigment (relative; pigments not named are taken as exact), or a matrix or
#'   data frame shaped like \code{S} (absolute, in the units of \code{S}, e.g.
#'   to include detection limits). Each draw then perturbs every measurement by
#'   its own uncertainty, adds any misfit beyond it (model error, estimated
#'   from the residuals), and scales the abundances by a perturbed Tchla.
#'   \code{uncertainty$noise} reports the residual, measurement and model-error
#'   variances. Needs \code{uncertainty = TRUE}.
#' @param seed Seed for reproducible results. An integer preserves the caller's
#'   RNG state.
#' @return A list with the elements of \code{simulated_annealing_old()}:
#'   \code{F matrix}, \code{RMSE}, \code{condition number},
#'   \code{Class abundances}, \code{Figure}, \code{MAE}, \code{Error} and,
#'   when annealing ran, \code{F_mat_iter} and \code{converge_plot} (the
#'   pigment ratios through the annealing, as plotted by
#'   \code{simulated_annealing_old()}); plus \code{Weighted RMSE} (see Details),
#'   \code{F interval} (lower, upper and sd of each ratio; by default the range
#'   of one standard deviation either side), \code{prior}, \code{score},
#'   \code{trace}, \code{weights}, \code{bounds}, \code{precision} (see
#'   \code{fit_pigments_prior()}), \code{identifiability} (the \code{pairs}
#'   table of \code{trade_limits()}), \code{prior_plot} (marginal
#'   likelihood through the annealing) and, with \code{uncertainty = TRUE},
#'   \code{Class abundances lower}, \code{Class abundances upper},
#'   \code{Class abundances sd} and \code{uncertainty} (median, mean, sd and
#'   diagnostics). With clusters, \code{F matrix}, \code{F interval} and
#'   \code{condition number} have one entry per cluster, and the convergence
#'   plot shows the ratios averaged over clusters.
#' @export
#'
#' @examples
#' \dontrun{
#' res <- simulated_annealing(Sm)
#' res$Figure
#' res[["Class abundances"]]
#' }
simulated_annealing <- function(S, Fmat = NULL, user_defined_min_max = NULL,
                                    do_matrix_checks = TRUE, clusters = NULL,
                                    prior_centre = NULL, anneal = TRUE, niter = 100L,
                                    weight.upper.bound = 30, tchla_weight = 1,
                                    weighting = c("bounded", "estimate"),
                                    weight_prior_n = 5, method = c("varpro", "gpu"),
                                    uncertainty = FALSE, ndraws = 1000L, level = 0.6827,
                                    uncertainty_method = c("laplace", "psis"),
                                    abundance_noise = TRUE, hyper_draws = 200L,
                                    widen_bounds = TRUE, max_widen = 2L, widen_factor = 2,
                                    widen_sole_markers = FALSE,
                                    widen_threshold = 2, anneal_subsample = 300L,
                                    cores = 1L,
                                    verbose = TRUE, seed = 1L, total_includes_dv = TRUE,
                                    step = NULL, check_converge = NULL, alt_pro_name = NULL,
                                    curvature = c("gauss_newton", "hessian"),
                                    class_groups = NULL, identifiability_threshold = 10,
                                    correlation = TRUE, prior_sd = NULL,
                                    test_absent = c("warn", "remove", "off"), absent_threshold = 0.02,
                                    absent_evidence = 10, detection_limit = 0,
                                    rare_marker = c("keep", "test"), rare_marker_fraction = 0.1,
                                    pigment_sd = NULL) {
  method <- match.arg(method)
  if (!is.null(alt_pro_name)) {
    alt <- tolower(colnames(S)) %in% tolower(alt_pro_name)
    if (sum(alt) == 1L) colnames(S)[alt] <- "Dvchla"
  }
  weighting <- match.arg(weighting)
  uncertainty_method <- match.arg(uncertainty_method)
  curvature <- match.arg(curvature)
  rare_marker <- match.arg(rare_marker)
  if (isTRUE(test_absent)) test_absent <- "remove"
  if (isFALSE(test_absent)) test_absent <- "off"
  test_absent <- match.arg(test_absent, c("warn", "remove", "off"))
  prep <- sa_new_prepare(S, Fmat, do_matrix_checks, clusters, detection_limit)
  if (!is.numeric(tchla_weight) || length(tchla_weight) != 1L || !is.finite(tchla_weight) ||
      tchla_weight <= 0) stop("tchla_weight must be a positive number.")
  weights <- if (weighting == "bounded") {
    sa_new_weights(prep, weight.upper.bound, tchla_weight)
  } else {
    estimate_weights(prep, user_defined_min_max, prior_centre, method, weight.upper.bound,
                     weight_prior_n, seed, total_includes_dv, cores, prior_sd = prior_sd)
  }
  # Remove small classes that the data do not support (see compare_models()).
  absent <- NULL
  all_classes <- rownames(prep$Fmat)
  if (test_absent != "off" && nrow(prep$Fmat) > 1L) {
    dv_names <- c("dvchl", "dvchla", "dv_chla")
    dv_pig <- which(tolower(colnames(prep$Fmat)) %in% dv_names)
    dv_owner <- if (length(dv_pig)) rownames(prep$Fmat)[prep$Fmat[, dv_pig] > 0] else character(0)
    protect <- detected_unique_markers(prep$S, prep$Fmat, detection_limit, rare_marker_fraction)
    rare <- attr(protect, "rare")
    attr(protect, "rare") <- NULL
    if (rare_marker == "test" && nrow(rare)) protect <- protect[setdiff(names(protect), rare$class)]
    for (g in setdiff(dv_owner, names(protect))) protect[g] <- "kept: carries DV chl a"
    sel <- screen_absent_groups(prep, weights, user_defined_min_max, prior_centre, method, seed,
                                total_includes_dv, cores, absent_threshold, absent_evidence,
                                protect = protect, prior_sd = prior_sd)
    absent <- sel$table
    # Flag small classes kept, or tested, only because a marker of their own
    # was seen in a few samples.
    rare <- rare[rare$class %in% absent$class, , drop = FALSE]
    if (nrow(rare)) {
      i <- match(rare$class, absent$class)
      if (rare_marker == "test")
        absent$note[i] <- sprintf("tested: %s detected in %d of %d samples (rare)", rare$pigment, rare$n,
                                  nrow(prep$S))
      fate <- if (rare_marker == "keep") "kept for the whole dataset"
              else ifelse(absent$favours_removal[i],
                          if (test_absent == "remove") "removed by the evidence test"
                          else "flagged by the evidence test (kept with test_absent = \"warn\")",
                          "kept by the evidence test")
      warning(paste(sprintf("%s was detected in only %d of %d samples (%.0f%%), so %s was %s", rare$pigment,
                            rare$n, nrow(prep$S), 100 * rare$n / nrow(prep$S), rare$class, fate),
                    collapse = "; "),
              ". If the group is not there, remove it from Fmat or raise detection_limit for that pigment; ",
              "rare_marker = \"test\" lets the evidence test decide; if it is there in those samples only, ",
              "consider fitting them as a separate cluster.", call. = FALSE)
    }
    flagged <- absent[absent$favours_removal, , drop = FALSE]
    describe <- function(t) paste(sprintf("%s (%.1f%% of Tchla; evidence for removal %+.1f = fit %+.1f, complexity penalty %+.1f)",
                                          t$class, t$mean_share, t$delta_log_evidence, t$delta_fit, t$delta_penalty),
                                  collapse = ", ")
    if (nrow(flagged) && test_absent == "warn") {
      warning("The pigments do not support these small group(s): ", describe(flagged),
              ". They may be absent, or below what the inversion can resolve; their abundances are reported ",
              "but are not reliable. test_absent = \"remove\" removes them; test_absent = \"off\" skips the test.",
              call. = FALSE)
    }
    removed <- if (test_absent == "remove") flagged$class else character(0)
    absent$removed <- absent$class %in% removed
    if (length(removed)) {
      prep$Fmat <- prep$Fmat[sel$keep, , drop = FALSE]
      if (!is.null(prior_centre) && !is.null(rownames(prior_centre)))
        prior_centre <- as.matrix(prior_centre)[sel$keep, , drop = FALSE]
      if (!is.null(prior_sd) && !is.null(rownames(prior_sd)))
        prior_sd <- as.matrix(prior_sd)[sel$keep, , drop = FALSE]
      if (!is.null(class_groups)) {
        class_groups <- lapply(class_groups, function(g) setdiff(as.character(g), removed))
        class_groups <- class_groups[lengths(class_groups) > 0L]
        if (!length(class_groups)) class_groups <- NULL
      }
      message("Removed group(s) the pigments do not support (absent, or too small to resolve): ",
              describe(flagged), ". Their abundances are 0 and their uncertainty NA. ",
              "test_absent = \"warn\" keeps them.")
    }
  }
  # Known measurement uncertainty of the pigments, in the units of the
  # normalised data used for fitting, and the relative uncertainty of Tchla.
  noise_sd <- abs_sd <- NULL
  if (!is.null(pigment_sd)) {
    if (!uncertainty || !abundance_noise)
      warning("pigment_sd is used only with uncertainty = TRUE and abundance_noise = TRUE.", call. = FALSE)
    abs_sd <- pigment_sd_matrix(pigment_sd, prep$S)
    noise_sd <- abs_sd / rowSums(as.matrix(prep$S))
  }
  S_chl <- prep$S_chl
  # Class Chl a is scaled to measured chlorophyll. A class carrying DV chl a
  # (Prochlorococcus) is set to the measured DV chl a, as in
  # simulated_annealing_old(), and the other classes share the remaining Tchla.
  # In an uncertainty draw with known pigment uncertainty, z holds that draw's
  # standard normal measurement errors (samples by pigments): Tchla and DV
  # chl a are perturbed by the same errors that were used in the draw's fit.
  dv_col <- which(tolower(colnames(prep$S)) %in% c("dvchl", "dvchla", "dv_chla"))
  dv_class <- if (length(dv_col) == 1L) which(prep$Fmat[, dv_col] > 0) else integer(0)
  rescale <- function(C, rows, z = NULL) {
    chl <- S_chl[rows]
    if (!is.null(z)) chl <- pmax(chl + abs_sd[rows, prep$reference] * z[, prep$reference], 0)
    if (length(dv_class)) {
      dv <- prep$S[rows, dv_col]
      if (!is.null(z)) dv <- pmax(dv + abs_sd[rows, dv_col] * z[, dv_col], 0)
      target <- if (total_includes_dv) pmax(chl - dv, 0) else chl
      others <- C[, -dv_class, drop = FALSE]
      total <- rowSums(others)
      total[total == 0] <- 1
      C[, -dv_class] <- others / total * target
      C[, dv_class] <- dv / length(dv_class)
      return(C)
    }
    total <- rowSums(C)
    total[total == 0] <- 1
    C / total * chl
  }
  fit <- fit_pigments_prior(prep$S_norm, prep$Fmat, user_defined_min_max,
                            clusters = prep$clusters, prior_centre = prior_centre,
                            do_matrix_checks = FALSE, method = method, weights = weights,
                            anneal = anneal, niter = niter, seed = seed, verbose = verbose,
                            total_includes_dv = total_includes_dv, uncertainty = uncertainty,
                            ndraws = ndraws, level = level,
                            uncertainty_method = uncertainty_method, cores = cores,
                            abundance_noise = abundance_noise, hyper_draws = hyper_draws,
                            widen_bounds = widen_bounds, max_widen = max_widen,
                            widen_sole_markers = widen_sole_markers,
                            widen_factor = widen_factor, widen_threshold = widen_threshold,
                            anneal_subsample = anneal_subsample, curvature = curvature,
                            class_groups = class_groups, correlation = correlation,
                            prior_sd = prior_sd, noise_sd = noise_sd,
                            .transform = rescale)

  per_cluster <- if (is.list(fit[["F matrix"]])) fit[["F matrix"]] else list(fit[["F matrix"]])
  labels <- unique(prep$clusters)
  condition <- vapply(seq_along(labels), function(i) {
    rows <- prep$clusters == labels[i]
    kappa(per_cluster[[i]] %*% t(prep$S_norm[rows, , drop = FALSE]), exact = TRUE)
  }, numeric(1))
  names(condition) <- as.character(labels)
  if (verbose) message("\nCondition number = ", paste(round(condition), collapse = ", "), "\n")

  # Removed classes are kept as columns of zeros, in the original order.
  pad <- function(x, fill = 0) {
    x <- as.data.frame(x)
    for (g in setdiff(all_classes, names(x))) x[[g]] <- fill
    x <- x[, c(intersect(all_classes, names(x)), setdiff(names(x), all_classes)), drop = FALSE]
    rownames(x) <- rownames(prep$S)
    x
  }
  abundances <- pad(rescale(fit[["Class abundances"]], seq_len(nrow(prep$S))))
  error <- fit$Error
  out <- list(
    "F matrix" = fit[["F matrix"]],
    "RMSE" = sqrt(mean(error^2)),
    "Weighted RMSE" = sqrt(mean(sweep(as.matrix(error), 2L, weights[colnames(error)], "*")^2)),
    "condition number" = if (length(condition) == 1L) unname(condition) else condition,
    "Class abundances" = abundances,
    "Figure" = phyto_figure(abundances),
    "MAE" = colMeans(abs(error)),
    "Error" = error,
    "F interval" = fit[["F interval"]],
    "prior" = fit$prior,
    "score" = fit$score,
    "trace" = fit$trace,
    "weights" = weights,
    "bounds" = fit$bounds,
    "precision" = fit$precision
  )
  if (!is.null(absent)) out$absent_test <- absent
  if (length(labels) > 1L) out$clusters <- prep$clusters
  groups_idx <- suppressWarnings(class_group_index(class_groups, colnames(abundances)))
  if (length(groups_idx)) {
    out[["Group abundances"]] <- as.data.frame(lapply(groups_idx, function(g)
      rowSums(abundances[, g, drop = FALSE])), check.names = FALSE, row.names = rownames(abundances))
  }
  if (!is.null(fit$trace)) {
    path <- attr(fit$trace, "ratios")
    if (!is.null(path)) {
      # Ratios through the annealing, plotted as in simulated_annealing_old().
      keep <- unique(round(seq(1, nrow(path), length.out = min(nrow(path), 101L))))
      b <- fit$bounds
      fm_iter <- data.frame(iter = rep(keep - 1L, each = nrow(b)),
                            phyto = rep(b$class, length(keep)),
                            pigment = rep(b$pigment, length(keep)),
                            ratio = as.vector(t(path[keep, , drop = FALSE])))
      out <- c(out, convergence_figure(fm_iter, nrow(path) - 1L))
    }
    out$prior_plot <- prior_trace_figure(fit$trace)
  }
  if (uncertainty) {
    frame <- function(x) {
      x <- as.data.frame(x)
      rownames(x) <- rownames(prep$S)
      x
    }
    out[["Class abundances lower"]] <- pad(fit$uncertainty$lower, NA_real_)
    out[["Class abundances upper"]] <- pad(fit$uncertainty$upper, NA_real_)
    out[["Class abundances sd"]] <- pad(fit$uncertainty$sd, NA_real_)
    if (!is.null(fit$uncertainty$groups)) {
      out[["Group abundances lower"]] <- frame(fit$uncertainty$groups$lower)
      out[["Group abundances upper"]] <- frame(fit$uncertainty$groups$upper)
      out[["Group abundances sd"]] <- frame(fit$uncertainty$groups$sd)
    }
    out$uncertainty <- fit$uncertainty
  }
  out$identifiability <- trade_limits(out)$pairs
  identifiability_warning(out$identifiability, identifiability_threshold)
  out
}

#' @rdname simulated_annealing
#' @param ... For \code{simulated_annealing_new()}: arguments passed to
#'   \code{simulated_annealing()}.
#' @export
simulated_annealing_new <- function(...) simulated_annealing(...)

# Data preparation shared by simulated_annealing(), chemtax() and compare_models():
# the same as simulated_annealing_old() (matrix checks, unit row sums).
sa_new_prepare <- function(S, Fmat, do_matrix_checks, clusters, detection_limit = 0) {
  if (is.data.frame(S)) S <- S[, !vapply(S, is.character, logical(1)), drop = FALSE]
  S <- as.matrix(S)
  if (is.null(clusters)) clusters <- rep(1L, nrow(S))
  if (length(clusters) != nrow(S) || anyNA(clusters))
    stop("clusters needs one non-missing label per row of S.")
  dv_names <- c("dvchl", "dvchla", "dv_chla")
  if (is.null(Fmat))
    Fmat <- if (any(tolower(colnames(S)) %in% dv_names)) phytoclass::Fp else phytoclass::Fm
  Fmat <- as.matrix(Fmat)
  dv <- which(tolower(colnames(S)) %in% dv_names)
  if (length(dv) == 1L) colnames(S)[dv] <- colnames(Fmat)[tolower(colnames(Fmat)) %in% dv_names][1]
  if (do_matrix_checks) {
    # Marker pigments of a single class that are detected in any sample are
    # never dropped by the 1% rule of Matrix_checks().
    Fpos <- as.matrix(Fmat)[, intersect(colnames(Fmat), colnames(S)), drop = FALSE] > 0
    own <- colnames(Fpos)[colSums(Fpos) == 1L & tolower(colnames(Fpos)) != "tchla"]
    keep_pigments <- own[vapply(own, function(p) {
      dl <- if (!is.null(names(detection_limit))) {
        if (p %in% names(detection_limit)) detection_limit[[p]] else 0
      } else detection_limit[1]
      any(is.finite(S[, p]) & S[, p] > dl)
    }, logical(1))]
    checked <- Matrix_checks(S, Fmat, keep_pigments = keep_pigments)
    S <- as.matrix(checked$Snew)
    Fmat <- as.matrix(checked$Fnew)
  }
  S <- S[, colnames(Fmat), drop = FALSE]
  reference <- which(tolower(colnames(S)) == "tchla")
  if (length(reference) != 1L) reference <- ncol(S)
  totals <- rowSums(S)
  if (any(totals <= 0)) stop("Every sample needs at least one nonzero pigment.")
  list(S = S, Fmat = Fmat, S_norm = S / totals, S_chl = S[, reference],
       reference = reference, clusters = clusters)
}

sa_new_weights <- function(prep, cap, tchla_weight) {
  w <- pmin(1 / colMeans(prep$S_norm), cap)
  w[prep$reference] <- tchla_weight
  stats::setNames(w, colnames(prep$S))
}

# Weights from the residuals: w_j = 1 / sigma_j, with sigma_j^2 shrunk towards
# the inverse-mean shape (sigma_j proportional to the column mean).
estimate_weights <- function(prep, user_defined_min_max, prior_centre, method, cap, nu,
                             seed, total_includes_dv, cores, maxit = 20L, prior_sd = NULL) {
  if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu) || nu <= 0)
    stop("weight_prior_n must be a positive number.")
  w0 <- pmin(1 / colMeans(prep$S_norm), cap)
  w <- w0
  for (it in seq_len(maxit)) {
    fit <- fit_pigments_prior(prep$S_norm, prep$Fmat, user_defined_min_max,
                              clusters = prep$clusters, prior_centre = prior_centre,
                              do_matrix_checks = FALSE, method = method, weights = w,
                              anneal = FALSE, seed = seed, prior_sd = prior_sd,
                              total_includes_dv = total_includes_dv, cores = cores)
    E <- fit$Error
    kappa2 <- mean(sweep(E, 2L, w0, "*")^2)
    sigma2 <- (colSums(E^2) + nu * kappa2 / w0^2) / (nrow(E) + nu)
    w_new <- 1 / sqrt(sigma2)
    w_new <- w_new * exp(mean(log(w0)) - mean(log(w_new)))
    change <- max(abs(log(w_new / w)))
    w <- w_new
    if (change < 0.01) break
  }
  if (change >= 0.01) warning("Weight estimation did not converge in ", maxit, " iterations.")
  stats::setNames(w, colnames(prep$S))
}

prior_trace_figure <- function(trace) {
  iter <- score <- series <- NULL
  long <- rbind(data.frame(iter = trace$iter, score = trace$score, series = "Current"),
                data.frame(iter = trace$iter, score = trace$best, series = "Best"))
  ggplot2::ggplot(long, ggplot2::aes(x = iter, y = score, color = series)) +
    ggplot2::geom_line() +
    ggplot2::labs(x = "Iteration Number", y = "Log marginal likelihood", color = NULL) +
    ggplot2::scale_color_manual(values = c(Best = "#0072B2", Current = "#999999")) +
    ggplot2::theme_bw()
}

# Absolute standard deviation of every measurement from pigment_sd: one number
# or a named vector (relative), or a matrix shaped like S (absolute).
pigment_sd_matrix <- function(pigment_sd, S) {
  S <- as.matrix(S)
  if (is.data.frame(pigment_sd) || is.matrix(pigment_sd)) {
    A <- as.matrix(pigment_sd)
    if (!is.null(colnames(A))) {
      missing <- setdiff(colnames(S), colnames(A))
      if (length(missing)) stop("pigment_sd lacks pigments: ", paste(missing, collapse = ", "))
      A <- A[, colnames(S), drop = FALSE]
    }
    if (!identical(dim(A), dim(S))) stop("pigment_sd must have one row per sample and one column per pigment.")
  } else {
    if (!is.numeric(pigment_sd)) stop("pigment_sd must be numeric.")
    rel <- if (is.null(names(pigment_sd))) {
      if (length(pigment_sd) != 1L) stop("An unnamed pigment_sd must be a single relative uncertainty.")
      rep(pigment_sd, ncol(S))
    } else {
      unknown <- setdiff(names(pigment_sd), colnames(S))
      if (length(unknown)) warning("pigment_sd: not in the data and ignored: ", paste(unknown, collapse = ", "),
                                   call. = FALSE)
      r <- pigment_sd[colnames(S)]
      r[is.na(r)] <- 0
      r
    }
    A <- sweep(abs(S), 2L, rel, "*")
  }
  storage.mode(A) <- "double"
  if (any(!is.finite(A)) || any(A < 0)) stop("pigment_sd must be finite and non-negative.")
  A
}
