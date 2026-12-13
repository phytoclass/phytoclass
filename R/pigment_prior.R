#' Fit pigment ratios with an annealed, data-calibrated prior
#'
#' Fits class abundances and pigment ratio matrices by variable projection,
#' with a Gaussian prior on the log pigment ratios. Simulated annealing searches
#' the prior itself: a centre shift for each free ratio and an overall prior
#' width. Each candidate prior is scored by its Laplace-approximated marginal
#' likelihood, which rewards priors that explain the data without letting the
#' prior collapse onto noise. When several clusters are supplied they share one
#' prior, so the prior is learned from all clusters while each keeps its own
#' ratio matrix.
#'
#' @inheritParams fit_pigments
#' @param clusters Optional vector, one label per row of \code{S}. Rows with the
#'   same label share a ratio matrix; all clusters share the prior.
#' @param method \code{"varpro"} (CPU) or \code{"gpu"} (CuPy, see
#'   \code{fit_pigments}).
#' @param prior_centre Optional ratio matrix (classes by pigments, like
#'   \code{Fmat}) giving the prior centre, e.g. culture-based ratios for the
#'   region. If NULL, a fifth column named \code{typical} in the bounds table
#'   gives the centre where it holds a positive value; otherwise the centre is
#'   the geometric midpoint of each min/max bound. The prior width is one
#'   quarter of the log range of the bounds.
#' @param anneal Search the prior by simulated annealing (default TRUE). With one
#'   cluster only the overall prior width is annealed (see \code{anneal_shifts}).
#'   In synthetic tests on single clusters this matched the fixed prior in
#'   accuracy and interval coverage. FALSE keeps the starting prior.
#' @param niter Annealing iterations over the prior.
#' @param temperature Starting and final annealing temperatures.
#' @param step Proposal standard deviation for random centre shifts, in prior
#'   standard deviations.
#' @param guided Probability that a proposal moves the prior centre towards the
#'   clusters' current posterior modes instead of a random shift.
#' @param anneal_subsample Clusters with more samples than this have their
#'   prior annealed, bounds widened and prior uncertainty assessed on a random
#'   subsample of this size; all samples are then fitted with the chosen prior
#'   and bounds. Inf uses every sample throughout (slower for large data).
#' @param n_starts Starts for each cluster's unpenalised fit: the prior centre
#'   and \code{n_starts - 1} Halton points within the bounds. The penalised fit
#'   starts from each of their results and keeps the best.
#' @param verbose Print progress every 25 iterations.
#' @param uncertainty Compute posterior intervals for the class abundances and
#'   ratios.
#' @param ndraws Posterior draws per cluster for \code{uncertainty}.
#' @param hyper_draws Uncertainty in the prior itself, for the intervals. When
#'   only the prior width is annealed (one cluster), the width is integrated
#'   over a grid of 13 values weighted by marginal likelihood; otherwise this is
#'   the number of Metropolis steps over the prior settings after annealing (at
#'   temperature 1). Interval draws are split across the priors, so the
#'   intervals include the uncertainty in the prior. Used with
#'   \code{uncertainty_method = "laplace"}; 0 uses the single annealed prior.
#' @param widen_bounds Widen any min/max bound that a fitted ratio presses on, by
#'   \code{widen_factor}, for up to \code{max_widen} rounds, keeping a widening
#'   only if the log marginal likelihood rises by at least
#'   \code{widen_threshold}. The prior centre and width stay those of the
#'   original bounds. The bounds used are returned as \code{bounds}.
#' @param max_widen,widen_factor,widen_threshold Controls for \code{widen_bounds}.
#' @param widen_sole_markers Allow the minimum of a class's only marker
#'   pigment (e.g. Syn:Zea) to be lowered. FALSE by default: a very small
#'   ratio for a sole marker lets the class act as almost pure chlorophyll a
#'   and absorb noise in Tchla. In simulations based on \code{Sp} this tripled
#'   the error in class fractions, while protecting sole markers kept almost
#'   all of the benefit of widening when ratios truly lie outside the bounds.
#' @param anneal_shifts Whether annealing searches a centre shift for every ratio
#'   as well as the overall prior width. NULL (default): only with more than one
#'   cluster; with a single cluster, shifting every centre overfits that cluster.
#' @param level Interval probability. The default, 0.6827, gives the range of
#'   one standard deviation either side (from the 15.9th to the 84.1th
#'   percentile of the draws); use 0.95 for 95% intervals.
#' @param uncertainty_method \code{"laplace"} (default): draws of the log ratios
#'   from the Laplace approximation at the best fit, truncated to the bounds.
#'   \code{"psis"}: the same draws reweighted towards the profiled posterior by
#'   Pareto-smoothed importance sampling (diagnostic \code{k} below 0.7). In
#'   synthetic tests, nominal 95% intervals for class abundances covered the
#'   truth 92% of the time with \code{"laplace"} and 83% with \code{"psis"}.
#' @param abundance_noise Include the sampling noise of each sample's
#'   abundances for given ratios (a parametric bootstrap of the residuals), as
#'   well as the uncertainty in the ratios. FALSE gives intervals for the ratio
#'   uncertainty alone.
#' @param cores Clusters fitted in parallel with \code{parallel::mclapply}
#'   (not on Windows, and not with \code{method = "gpu"}).
#' @param sigma2 Optional residual variance (one value, or one per cluster) in
#'   place of the estimate from the unpenalised fit. Used by
#'   \code{compare_models()} so that models share one noise level.
#' @param curvature How the curvature of the data fit is computed for the
#'   Laplace approximation (marginal likelihood and intervals).
#'   \code{"gauss_newton"} (default): the projected Gauss-Newton
#'   approximation, which holds each sample's active classes fixed and drops
#'   second-order residual terms; positive semi-definite by construction and
#'   one evaluation per curvature. \code{"hessian"}: the Hessian of the
#'   profiled loss, by central differences of its exact gradient. In synthetic
#'   tests both gave the same accuracy and interval coverage as version
#'   3.0.0.9000. Either way the data curvature is recomputed at the final
#'   ratios and negative eigenvalues (a ratio pressed on its bound, or a flat
#'   direction) are set to zero, so the prior alone sets the precision along
#'   them. Diagnostics are returned as \code{precision}.
#' @param class_groups Optional named list of class names, e.g.
#'   \code{list(Combined = c("Diatoms-2", "Haptophytes"))}. With
#'   \code{uncertainty = TRUE}, the summed abundance of each group is computed
#'   within every draw, so its interval reflects the negative correlation
#'   between classes that the pigments cannot separate (the interval of a sum
#'   is usually much narrower than the sum of the intervals).
#' @param correlation Return \code{uncertainty$correlation}, the mean over
#'   samples of the correlation between class abundances across draws. Costs
#'   about as much again as the draws for many classes; FALSE skips it (e.g.
#'   for satellite data).
#' @param prior_sd Optional matrix (classes by pigments, like \code{Fmat}) of
#'   prior standard deviations on the log scale for individual ratios, e.g.
#'   from independent culture or field data. If NULL, a column named
#'   \code{sd_log} in the bounds table gives them where it holds a positive
#'   value. Other ratios keep the default of one quarter of the log range of
#'   their bounds. Annealing scales all widths by one common factor.
#' @param noise_sd Optional matrix shaped like \code{S} of the measurement
#'   standard deviation of every value, in the units of \code{S}. With
#'   \code{uncertainty = TRUE}, the abundance noise of each draw uses these, plus
#'   any misfit beyond them (model error, estimated from the residuals), instead
#'   of one residual variance for all values. \code{simulated_annealing()}
#'   builds it from \code{pigment_sd}.
#' @param .transform Internal: function(C, rows, z) applied to each draw's
#'   abundances before the intervals are summarised, where \code{z} holds the
#'   standard normal measurement errors of that draw (samples by pigments, or
#'   NULL). Used by \code{simulated_annealing()} to scale abundances to the
#'   same perturbed Tchla and DV chl a used in the draw; leave NULL.
#' @return A list with \code{F matrix} (a matrix, or a list per cluster),
#'   \code{F interval} (posterior lower, upper and sd of each ratio; by default
#'   the range of one standard deviation either side),
#'   \code{Class abundances} in original row order, \code{Error}, \code{RMSE},
#'   \code{prior} (centre and log-scale sd of the selected prior),
#'   \code{sigma2} (residual variance per cluster), \code{score} (log marginal
#'   likelihood of the selected prior, up to a constant), \code{trace},
#'   \code{weights}, \code{method} and, with \code{uncertainty = TRUE},
#'   \code{uncertainty}: lower, median and upper bounds, mean and sd of every
#'   class abundance, with the PSIS diagnostic \code{k} and effective sample size
#'   per cluster for \code{"psis"}, \code{correlation} (mean over samples
#'   of the correlation between class abundances across draws), \code{groups}
#'   (summaries for \code{class_groups}) and \code{ratio_only} (summaries
#'   without the abundance noise, from the same draws). \code{F interval} then
#'   comes from the same draws. \code{precision} gives, per cluster, the
#'   smallest eigenvalue of the data curvature before clipping, how many
#'   eigenvalues were clipped, the condition number of the posterior precision,
#'   and the weakest posterior direction: the share of its precision that comes
#'   from the data (near 0 means the prior alone sets it) and the ratios that
#'   load on it.
#' @export
fit_pigments_prior <- function(S, Fmat = phytoclass::Fm, user_defined_min_max = NULL,
                               clusters = NULL, prior_centre = NULL,
                               do_matrix_checks = missing(Fmat),
                               method = c("varpro", "gpu"), weights = NULL,
                               anneal = TRUE, niter = 100L, temperature = c(1, 0.01),
                               step = 0.5, guided = 0.5, n_starts = 4L, seed = 1L, maxit = 500L,
                               chunk_size = NULL, total_includes_dv = TRUE,
                               verbose = FALSE, uncertainty = FALSE, ndraws = 1000L,
                               level = 0.6827, uncertainty_method = c("laplace", "psis"),
                               abundance_noise = TRUE, hyper_draws = 200L,
                               widen_bounds = TRUE, max_widen = 2L, widen_factor = 2,
                               widen_threshold = 2, widen_sole_markers = FALSE, anneal_shifts = NULL,
                               anneal_subsample = 300L, cores = 1L, sigma2 = NULL,
                               curvature = c("gauss_newton", "hessian"), class_groups = NULL,
                               correlation = TRUE, prior_sd = NULL, noise_sd = NULL,
                               .transform = NULL) {
  check <- do_matrix_checks
  method <- match.arg(method)
  uncertainty_method <- match.arg(uncertainty_method)
  curvature <- match.arg(curvature)
  for (x in list(niter, n_starts, maxit, ndraws, cores)) {
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < 1 || x != floor(x))
      stop("niter, n_starts, maxit, ndraws and cores must be positive integers.")
  }
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1)
    stop("level must be between 0 and 1.")
  if (!is.numeric(hyper_draws) || length(hyper_draws) != 1L || hyper_draws < 0)
    stop("hyper_draws must be zero or a positive integer.")
  if (!is.numeric(max_widen) || length(max_widen) != 1L || max_widen < 0)
    stop("max_widen must be zero or a positive integer.")
  if (!is.numeric(widen_factor) || length(widen_factor) != 1L || widen_factor <= 1)
    stop("widen_factor must be greater than 1.")
  if (method == "gpu" || .Platform$OS.type == "windows") cores <- 1L
  plapply <- function(X, FUN) {
    if (cores > 1L && length(X) > 1L) parallel::mclapply(X, FUN, mc.cores = cores)
    else lapply(X, FUN)
  }
  if (!is.numeric(guided) || length(guided) != 1L || guided < 0 || guided > 1)
    stop("guided must be a probability.")
  if (!is.numeric(temperature) || length(temperature) != 2L ||
      any(!is.finite(temperature) | temperature <= 0))
    stop("temperature must be two positive numbers.")
  if (is.null(chunk_size)) chunk_size <- if (method == "gpu") 262144L else 4096L
  if (is.data.frame(S)) S <- S[, !vapply(S, is.character, logical(1)), drop = FALSE]
  S <- as.matrix(S)
  if (is.null(clusters)) clusters <- rep(1L, nrow(S))
  if (length(clusters) != nrow(S) || anyNA(clusters))
    stop("clusters needs one non-missing label per row of S.")
  panel <- pigment_panel(S, Fmat, missing(Fmat), user_defined_min_max, check,
                         total_includes_dv, weights)
  S <- panel$S
  Fmat <- panel$Fmat
  lower <- panel$lower
  upper <- panel$upper
  weights <- panel$weights

  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    if (had_seed) saved_seed <- get(".Random.seed", .GlobalEnv)
    on.exit(if (had_seed) assign(".Random.seed", saved_seed, .GlobalEnv)
            else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
              rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }

  free <- which(upper > lower)
  m <- length(free)
  # Log-scale bounds; a zero minimum is floored at 1/1000 of the maximum.
  lo <- log(pmax(lower[free], 1e-3 * upper[free]))
  hi <- log(upper[free])
  mid <- (lo + hi) / 2
  s0 <- (hi - lo) / 4
  if (is.null(prior_centre))
    prior_centre <- typical_centre(if (is.null(user_defined_min_max)) phytoclass::min_max
                                   else user_defined_min_max, Fmat, free)
  if (!is.null(prior_centre)) {
    prior_centre <- as.matrix(prior_centre)
    if (!all(dim(prior_centre) == dim(Fmat)) && !is.null(dimnames(prior_centre)) &&
        all(rownames(Fmat) %in% rownames(prior_centre)) &&
        all(colnames(Fmat) %in% colnames(prior_centre)))
      prior_centre <- prior_centre[rownames(Fmat), colnames(Fmat), drop = FALSE]
    partial <- isTRUE(attr(prior_centre, "partial"))
    given <- prior_centre[free]
    if (!all(dim(prior_centre) == dim(Fmat)) ||
        (!partial && (any(!is.finite(given)) || any(given <= 0))))
      stop("prior_centre needs a positive ratio for every free entry of Fmat.")
    use <- is.finite(given) & given > 0
    mid[use] <- pmin(pmax(log(given[use]), lo[use]), hi[use])
  }
  if (is.null(prior_sd))
    prior_sd <- table_column(if (is.null(user_defined_min_max)) phytoclass::min_max
                             else user_defined_min_max, Fmat, free, "sd_log")
  if (!is.null(prior_sd)) {
    prior_sd <- as.matrix(prior_sd)
    if (!all(dim(prior_sd) == dim(Fmat)) && !is.null(dimnames(prior_sd)) &&
        all(rownames(Fmat) %in% rownames(prior_sd)) && all(colnames(Fmat) %in% colnames(prior_sd)))
      prior_sd <- prior_sd[rownames(Fmat), colnames(Fmat), drop = FALSE]
    if (!all(dim(prior_sd) == dim(Fmat)))
      stop("prior_sd must have one row per class and one column per pigment, like Fmat.")
    given <- prior_sd[free]
    use <- is.finite(given) & given > 0
    if (any(is.finite(given) & given < 0)) stop("prior_sd must be positive.")
    s0[use] <- given[use]
  }
  build <- function(theta) {
    F <- lower
    F[free] <- exp(theta)
    F
  }

  labels <- unique(clusters)
  if (is.null(anneal)) anneal <- TRUE
  # With one cluster, tuning a centre for every ratio overfits that cluster, so
  # annealing searches only the overall prior width.
  if (is.null(anneal_shifts)) anneal_shifts <- length(labels) > 1L
  if (!is.logical(anneal) || length(anneal) != 1L || is.na(anneal))
    stop("anneal must be TRUE, FALSE or NULL.")
  groups <- lapply(labels, function(l) which(clusters == l))
  units <- lapply(groups, function(rows) {
    Sc <- S[rows, , drop = FALSE]
    list(rows = rows, n = length(rows),
         eval = pigment_evaluator(Sc, weights, method, chunk_size))
  })

  k <- nrow(Fmat)
  transform <- if (is.null(.transform)) function(C, rows, z = NULL) C else .transform
  probs <- c((1 - level) / 2, 0.5, (1 + level) / 2)
  groups_idx <- class_group_index(class_groups, rownames(Fmat))
  if (!is.null(noise_sd)) {
    noise_sd <- as.matrix(noise_sd)
    if (!identical(dim(noise_sd), dim(S))) stop("noise_sd must have the same shape as S.")
    if (any(!is.finite(noise_sd)) || any(noise_sd < 0)) stop("noise_sd must be finite and non-negative.")
  }
  # Measurement variance of each weighted value, and the model error left
  # over in a unit's residual variance.
  measurement_var <- function(u) if (is.null(noise_sd)) NA_real_ else
    mean(sweep(noise_sd[u$rows, , drop = FALSE], 2L, weights, "*")^2)
  model_error_var <- function(u) if (is.null(noise_sd)) u$sigma2 else max(u$sigma2 - measurement_var(u), 0)

  # Abundance summaries for one cluster from a matrix of log-ratio draws (one
  # row per draw; zero columns when every ratio is fixed). Every summary,
  # including group sums and the correlation between classes, is computed
  # within each draw.
  summarise_draws <- function(u, theta) {
    nd <- nrow(theta)
    block <- max(1L, floor(5e6 / (k * nd)))
    starts <- seq.int(1L, u$n, by = block)
    tau2 <- model_error_var(u)
    blocks <- lapply(starts, function(first) {
      rows <- u$rows[seq.int(first, min(first + block - 1L, u$n))]
      nr <- length(rows)
      ev <- if (length(starts) == 1L) u$eval
            else pigment_evaluator(S[rows, , drop = FALSE], weights, method, chunk_size)
      obs_w <- t(sweep(S[rows, , drop = FALSE], 2L, weights, "*"))
      # Known measurement sd of every weighted value (pigments by samples);
      # misfit beyond it is model error with variance tau2.
      meas_sd <- if (is.null(noise_sd)) NULL
                 else t(sweep(noise_sd[rows, , drop = FALSE], 2L, weights, "*"))
      X <- matrix(NA_real_, nr * k, nd)
      X0 <- if (abundance_noise) X else NULL
      G <- if (length(groups_idx)) matrix(NA_real_, nr * length(groups_idx), nd) else NULL
      for (d in seq_len(nd)) {
        F <- build(theta[d, ])
        C <- ev(F, collect = TRUE)$C
        if (abundance_noise) {
          X0[, d] <- as.vector(transform(C, rows))
          # Parametric bootstrap of each sample given this ratio matrix:
          # refit the abundances to the fitted pigments plus residual noise.
          design <- t(sweep(F, 2L, weights, "*"))
          y <- design %*% t(C) + sqrt(tau2) * matrix(stats::rnorm(length(obs_w)), nrow(obs_w))
          if (!is.null(meas_sd)) {
            # One measurement error per value and draw, used both here and
            # when the abundances are scaled to the measured Tchla and DV chl a.
            Z <- matrix(stats::rnorm(length(obs_w)), nrow(obs_w))
            y <- y + meas_sd * Z
          }
          C <- t(pigment_coefficients(design, crossprod(design), y))
        }
        Ct <- if (abundance_noise && !is.null(meas_sd)) transform(C, rows, t(Z)) else transform(C, rows)
        X[, d] <- as.vector(Ct)
        if (!is.null(G))
          G[, d] <- vapply(groups_idx, function(g) rowSums(Ct[, g, drop = FALSE]), numeric(nr))
      }
      list(rows = rows, main = row_summary(X, probs),
           ratio_only = if (abundance_noise) row_summary(X0, probs),
           groups = if (!is.null(G)) row_summary(G, probs),
           cor = if (correlation) draw_correlation(X, nr, k))
    })
    fq <- if (ncol(theta)) row_summary(t(exp(theta)), probs) else NULL
    list(blocks = blocks, F_lower = fq$q[, 1], F_upper = fq$q[, 3], F_sd = fq$sd)
  }
  # Gather the per-cluster summaries into matrices in the original row order.
  assemble_draws <- function(per) {
    empty <- function(cols) {
      x <- lapply(1:5, function(i) matrix(NA_real_, nrow(S), length(cols),
                                          dimnames = list(rownames(S), cols)))
      stats::setNames(x, c("lower", "median", "upper", "mean", "sd"))
    }
    fill <- function(target, sm, rows, ncol) {
      shape <- function(v) matrix(v, length(rows), ncol)
      target$lower[rows, ] <- shape(sm$q[, 1])
      target$median[rows, ] <- shape(sm$q[, 2])
      target$upper[rows, ] <- shape(sm$q[, 3])
      target$mean[rows, ] <- shape(sm$mean)
      target$sd[rows, ] <- shape(sm$sd)
      target
    }
    out <- empty(rownames(Fmat))
    ratio_only <- if (abundance_noise) empty(rownames(Fmat))
    grp <- if (length(groups_idx)) empty(names(groups_idx))
    cor_sum <- cor_n <- matrix(0, k, k)
    for (p in per) for (bl in p$blocks) {
      out <- fill(out, bl$main, bl$rows, k)
      if (abundance_noise) ratio_only <- fill(ratio_only, bl$ratio_only, bl$rows, k)
      if (!is.null(grp)) grp <- fill(grp, bl$groups, bl$rows, length(groups_idx))
      if (correlation) {
        cor_sum <- cor_sum + bl$cor$sum
        cor_n <- cor_n + bl$cor$n
      }
    }
    corr <- NULL
    if (correlation) {
      corr <- ifelse(cor_n > 0, cor_sum / pmax(cor_n, 1), NA_real_)
      dimnames(corr) <- list(rownames(Fmat), rownames(Fmat))
    }
    c(out, list(correlation = corr, groups = grp, ratio_only = ratio_only))
  }

  noise_table <- function(units) {
    out <- data.frame(cluster = as.character(labels),
                      residual_var = vapply(units, `[[`, numeric(1), "sigma2"),
                      measurement_var = vapply(units, measurement_var, numeric(1)),
                      model_error_var = vapply(units, model_error_var, numeric(1)),
                      stringsAsFactors = FALSE)
    out$measurement_share <- out$measurement_var / out$residual_var
    out
  }

  if (m == 0L) {
    # Every ratio is fixed: the abundances are still uncertain through the
    # residual noise of each sample.
    dof_free <- max(1, ncol(S) - k)
    units <- lapply(seq_along(units), function(i) {
      u <- units[[i]]
      fit <- u$eval(build(numeric(0)))
      s2 <- if (is.null(sigma2)) max(2 * fit$loss / (u$n * dof_free), .Machine$double.eps)
            else rep_len(sigma2, length(units))[i]
      c(u, list(theta = numeric(0), sigma2 = s2))
    })
    # With nothing to integrate over, the log evidence is minus the scaled misfit
    # (the same scale as the score of models with free ratios).
    score0 <- -sum(vapply(units, function(u) u$eval(build(numeric(0)))$loss / u$sigma2, numeric(1)))
    result <- prior_result(units, build, S, Fmat, weights, lower, upper, free, mid, s0,
                           list(delta = numeric(0), logtau = 0), score0, NULL, method,
                           labels, level)
    if (uncertainty) {
      seeds <- sample.int(.Machine$integer.max, length(units))
      per <- plapply(seq_along(units), function(i) {
        set.seed(seeds[i])
        summarise_draws(units[[i]], matrix(0, ndraws, 0))
      })
      result$uncertainty <- c(assemble_draws(per), list(level = level, method = "fixed ratios",
                                                        ndraws = ndraws, noise = noise_table(units)))
    }
    return(result)
  }

  # Profiled objective in log-ratio space, for a prior (mu, s) or none.
  objective <- function(u, theta, mu, s, prior) {
    out <- u$eval(build(theta))
    g <- out$grad[free] * exp(theta)
    if (!prior) return(list(f = out$loss, g = g))
    z <- (theta - mu) / s
    list(f = out$loss / u$sigma2 + sum(z^2) / 2, g = g / u$sigma2 + z / s)
  }
  optimise <- function(u, theta0, mu = NULL, s = NULL, prior = TRUE) {
    last <- NULL
    cached <- function(p) {
      if (is.null(last) || !identical(last$p, p))
        last <<- c(list(p = p), objective(u, p, mu, s, prior))
      last
    }
    o <- stats::optim(pmin(pmax(theta0, lo), hi), function(p) cached(p)$f,
                      function(p) cached(p)$g, method = "L-BFGS-B", lower = lo,
                      upper = hi, control = list(maxit = maxit, factr = 1e5))
    list(theta = o$par, f = o$value, converged = o$convergence == 0L)
  }
  # Hessian of the profiled data loss, by differencing the exact gradient:
  # forward differences while annealing, central differences (one-sided only
  # at a bound) for the final precision.
  data_hessian <- function(u, theta, central = FALSE) {
    h <- 1e-4
    grad <- function(th) objective(u, th, NULL, NULL, FALSE)$g
    g0 <- grad(theta)
    H <- vapply(seq_len(m), function(j) {
      e <- numeric(m)
      e[j] <- h
      up <- theta[j] + h <= hi[j]
      down <- theta[j] - h >= lo[j]
      if (central && up && down) (grad(theta + e) - grad(theta - e)) / (2 * h)
      else if (up) (grad(theta + e) - g0) / h
      else (g0 - grad(theta - e)) / h
    }, numeric(m))
    (H + t(H)) / 2
  }
  # Projected Gauss-Newton curvature: with each sample's active classes held
  # fixed, sum over samples of J' (I - P) J, where J is the derivative of the
  # weighted fitted pigments with respect to the log ratios and P = Q Q'
  # projects onto the active classes' weighted pigment profiles (Q from an SVD).
  # Samples sharing an active set are summed together.
  k_free <- (free - 1L) %% k + 1L
  p_free <- (free - 1L) %/% k + 1L
  gn_hessian <- function(u, theta) {
    F <- build(theta)
    C <- u$eval(F, collect = TRUE)$C
    design <- t(sweep(F, 2L, weights, "*"))
    a <- weights[p_free] * exp(theta)
    M1 <- outer(a, a) * outer(p_free, p_free, "==")
    active <- C > 1e-12 * max(C, 1e-300)
    pattern <- apply(active, 1L, function(x) paste(which(x), collapse = ","))
    H <- matrix(0, m, m)
    for (pat in unique(pattern)) {
      r <- which(pattern == pat)
      A <- which(active[r[1], ])
      CC <- crossprod(C[r, k_free, drop = FALSE])
      T2 <- 0
      if (length(A)) {
        # Orthonormal basis of the active profiles by SVD, so that nearly
        # dependent profiles do not make the projection unstable.
        sv <- svd(design[, A, drop = FALSE], nv = 0L)
        keep <- sv$d > max(dim(design)) * max(sv$d) * .Machine$double.eps
        Q <- sv$u[, keep, drop = FALSE]
        W <- t(Q[p_free, , drop = FALSE] * a)
        T2 <- crossprod(W)
      }
      H <- H + (M1 - T2) * CC
    }
    (H + t(H)) / 2
  }
  # Data curvature with negative eigenvalues set to zero, so that the prior
  # alone sets the precision along flat or bound-pressed directions.
  curvature_at <- function(u, theta, central = FALSE) {
    H <- if (curvature == "gauss_newton") gn_hessian(u, theta) else data_hessian(u, theta, central)
    e <- eigen(H, symmetric = TRUE)
    tol <- 1e-8 * max(abs(e$values), .Machine$double.xmin)
    list(H = e$vectors %*% (pmax(e$values, 0) * t(e$vectors)), min = min(e$values),
         clipped = sum(e$values < -tol))
  }
  log_det <- function(H) {
    v <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    sum(log(pmax(v, 1e-10 * max(abs(v)))))
  }

  # Unpenalised fits give each cluster's residual variance and a warm start.
  # The whole fit (unpenalised starts, penalised fit, prior annealing) for the
  # current log-ratio bounds lo and hi; rerun after any bound is widened.
  run_fit <- function(units, warm = NULL, hyper0 = NULL, n_iter = niter) {
      dof_free <- ncol(S) - nrow(Fmat)
      if (!is.null(sigma2)) {
        if (!is.numeric(sigma2) || !length(sigma2) %in% c(1L, length(units)) ||
            any(!is.finite(sigma2) | sigma2 <= 0)) stop("sigma2 must be positive, one per cluster.")
        sigma2 <- rep_len(sigma2, length(units))
      }
      # Deterministic starts (Halton points within the bounds) so results do not
      # depend on the random stream and match the Python implementation.
      halton_starts <- lapply(seq_len(n_starts - 1L), function(i) lo + halton_point(i, m) * (hi - lo))
      # After a widening, start from the previous solution (still inside the
      # wider bounds) and the prior centre instead of the full set of starts.
      starts <- if (is.null(warm)) lapply(units, function(u) c(list(mid), halton_starts))
                else lapply(warm, function(th) list(th, mid))
      units <- plapply(seq_along(units), function(i) {
        u <- units[[i]]
        best <- NULL
        u$candidates <- list()
        for (start in starts[[i]]) {
          fit <- optimise(u, start, prior = FALSE)
          u$candidates[[length(u$candidates) + 1L]] <- fit$theta
          if (is.null(best) || fit$f < best$f) best <- fit
        }
        dof <- u$n * dof_free - m
        if (dof < 1) {
          warning("Fewer observations than parameters in a cluster; its noise ",
                  "variance is a rough estimate.")
          dof <- max(1, u$n * ncol(S) / 2)
        }
        u$sigma2 <- if (is.null(sigma2)) max(2 * best$f / dof, .Machine$double.eps) else sigma2[i]
        u$theta <- best$theta
        u$H <- NULL
        u
      })

      # Score a prior: Laplace log marginal likelihood summed over clusters, plus
      # a standard normal hyperprior on centre shifts and on log(width) / log(2).
      score_prior <- function(hyper, units, fresh = FALSE) {
        mu <- mid + hyper$delta * s0
        s <- s0 * exp(hyper$logtau)
        total <- -sum(hyper$delta^2) / 2 - (hyper$logtau / log(2))^2 / 2
        units <- plapply(units, function(u) {
          fit <- optimise(u, u$theta, mu, s)
          # The finite-difference Hessian is reused while the ratios move
          # little during annealing, and recomputed (central differences) for
          # the final fit.
          if (fresh || curvature == "gauss_newton" || is.null(u$H) ||
              max(abs(fit$theta - u$H_at)) > 0.1) {
            cv <- curvature_at(u, fit$theta, central = fresh)
            u$H <- cv$H
            u$H_min <- cv$min
            u$H_clipped <- cv$clipped
            u$H_at <- fit$theta
          }
          post <- u$H / u$sigma2 + diag(1 / s^2, m)
          u$theta <- fit$theta
          u$post <- post
          u$score <- -fit$f - log_det(post) / 2 - sum(log(s))
          u
        })
        list(score = total + sum(vapply(units, `[[`, numeric(1), "score")), units = units)
      }

      score_prior_outer <<- score_prior
      # Start the penalised fit from both the prior centre and the best
      # unpenalised fit, and keep the better, so the result does not depend on
      # which random start won the unpenalised stage.
      # After a widening, also start from the previous solution under the previous
      # prior, so a wider round can only start from a solution at least as good.
      mu0 <- if (is.null(hyper0)) mid else mid + hyper0$delta * s0
      sd0 <- if (is.null(hyper0)) s0 else s0 * exp(hyper0$logtau)
      units <- plapply(seq_along(units), function(i) {
        u <- units[[i]]
        starts_p <- c(list(mid), u$candidates, if (!is.null(warm)) list(warm[[i]]))
        fits <- lapply(starts_p, function(th) optimise(u, th, mu0, sd0))
        u$theta <- fits[[which.min(vapply(fits, `[[`, numeric(1), "f"))]]$theta
        u$candidates <- NULL
        u
      })
      hyper <- if (is.null(hyper0)) list(delta = numeric(m), logtau = 0) else hyper0
      current <- score_prior(hyper, units)
      best <- list(hyper = hyper, state = current)
      trace <- NULL
      if (anneal) {
        temps <- temperature[1] * (temperature[2] / temperature[1])^((seq_len(n_iter) - 1) /
                                                                       max(1, n_iter - 1))
        trace <- data.frame(iter = seq_len(n_iter), temperature = temps, score = NA_real_,
                            accepted = FALSE, best = NA_real_)
        # Ratios of the current state at each step (mean over clusters), for a
        # convergence plot like that of simulated_annealing_old().
        mean_theta <- function(st) Reduce(`+`, lapply(st$units, `[[`, "theta")) / length(st$units)
        path <- matrix(NA_real_, n_iter + 1L, m)
        path[1L, ] <- exp(mean_theta(current))
        for (it in seq_len(n_iter)) {
          proposal <- hyper
          if (!anneal_shifts) {
            proposal$logtau <- min(max(proposal$logtau + stats::rnorm(1, 0, 0.3), log(0.25)),
                                   log(4))
          } else if (stats::runif(1) < guided) {
            # Empirical-Bayes move: shift the centre part of the way towards the
            # mean of the clusters' current posterior modes.
            target <- Reduce(`+`, lapply(current$units, `[[`, "theta")) / length(current$units)
            towards <- (target - (mid + hyper$delta * s0)) / s0
            proposal$delta <- pmin(pmax(hyper$delta + stats::runif(1, 0.3, 1) * towards, -3), 3)
          } else {
            pick <- sample.int(m, min(m, sample.int(3L, 1L)))
            proposal$delta[pick] <- pmin(pmax(proposal$delta[pick] +
                                                stats::rnorm(length(pick), 0, step), -3), 3)
          }
          if (anneal_shifts && stats::runif(1) < 0.25)
            proposal$logtau <- min(max(proposal$logtau + stats::rnorm(1, 0, 0.3),
                                       log(0.25)), log(4))
          candidate <- score_prior(proposal, current$units)
          gain <- candidate$score - current$score
          if (gain >= 0 || stats::runif(1) < exp(gain / temps[it])) {
            hyper <- proposal
            current <- candidate
            trace$accepted[it] <- TRUE
            if (current$score > best$state$score) best <- list(hyper = hyper, state = current)
          }
          trace$score[it] <- current$score
          trace$best[it] <- best$state$score
          path[it + 1L, ] <- exp(mean_theta(current))
          if (verbose && it %% 25L == 0L)
            message(sprintf("iteration %d  T %.3g  score %.4f  best %.4f", it, temps[it],
                            current$score, best$state$score))
        }
      }
      if (anneal) attr(trace, "ratios") <- path
    list(units = units, best = best, trace = trace)
  }
  score_prior_outer <- NULL
  # Search the prior on a random subsample of large clusters (the prior is a
  # property of the ratios, not of each sample), then refit all samples with the
  # chosen prior and bounds.
  if (!is.numeric(anneal_subsample) || length(anneal_subsample) != 1L || anneal_subsample < 30)
    stop("anneal_subsample must be a number of at least 30 (use Inf for no subsampling).")
  sigma2_user <- sigma2
  subsampled <- vapply(units, function(u) u$n > anneal_subsample, logical(1))
  base_units <- lapply(units, function(u) {
    if (u$n <= anneal_subsample) return(u)
    rows <- u$rows[sort(sample.int(u$n, anneal_subsample))]
    list(rows = rows, n = length(rows),
         eval = pigment_evaluator(S[rows, , drop = FALSE], weights, method, chunk_size))
  })
  bounds_log <- data.frame(class = rownames(Fmat)[row(Fmat)[free]],
                           pigment = colnames(Fmat)[col(Fmat)[free]],
                           min = lower[free], max = upper[free], min_used = exp(lo),
                           max_used = exp(hi),
                           widened = 0L, stringsAsFactors = FALSE)
  previous <- NULL
  for (round in 0:max_widen) {
    fit_state <- if (is.null(previous)) run_fit(base_units)
                 else run_fit(base_units, warm = lapply(previous$state$best$state$units, `[[`, "theta"),
                              hyper0 = previous$state$best$hyper, n_iter = ceiling(niter / 2))
    if (!is.null(previous) &&
        fit_state$best$state$score - previous$state$best$state$score < widen_threshold) {
      # Widening did not raise the marginal likelihood enough: keep the
      # previous bounds and fit.
      lo <- previous$lo
      hi <- previous$hi
      bounds_log$widened <- previous$widened
      fit_state <- previous$state
      best <- fit_state$best
      trace <- fit_state$trace
      break
    }
    best <- fit_state$best
    trace <- fit_state$trace
    if (!widen_bounds || round == max_widen) break
    previous <- list(state = fit_state, lo = lo, hi = hi, widened = bounds_log$widened)
    # Hold the noise variance at its first estimate so scores stay comparable
    # across widening rounds.
    if (is.null(sigma2)) sigma2 <- vapply(best$state$units, `[[`, numeric(1), "sigma2")
    thetas <- do.call(rbind, lapply(best$state$units, `[[`, "theta"))
    tol <- 1e-6 * (hi - lo)
    at_lo <- apply(thetas <= rep(lo + tol, each = nrow(thetas)), 2L, any)
    at_hi <- apply(thetas >= rep(hi - tol, each = nrow(thetas)), 2L, any)
    # A class with a single marker pigment is never given a lower minimum for
    # it: a very small marker ratio turns the class into a near-pure
    # chlorophyll a class that absorbs noise in Tchla (e.g. Syn:Zea,
    # Cryptophytes:Allo).
    if (!widen_sole_markers) at_lo[tabulate(k_free, k)[k_free] == 1L] <- FALSE
    if (!any(at_lo | at_hi)) break
    lo[at_lo] <- lo[at_lo] - log(widen_factor)
    hi[at_hi] <- hi[at_hi] + log(widen_factor)
    bounds_log$widened[at_lo | at_hi] <- bounds_log$widened[at_lo | at_hi] + 1L
    if (verbose) message("Widening ", sum(at_lo | at_hi), " ratio bound(s) hit by the fit.")
  }
  if (any(subsampled)) {
    dof_free <- ncol(S) - nrow(Fmat)
    full <- lapply(seq_along(units), function(i) {
      fitted <- best$state$units[[i]]
      if (!subsampled[i]) return(fitted)
      u <- units[[i]]
      if (is.null(sigma2_user)) {
        u$sigma2 <- 1
        f0 <- optimise(u, fitted$theta, prior = FALSE)
        u$sigma2 <- max(2 * f0$f / max(1, u$n * dof_free - m), .Machine$double.eps)
      } else {
        u$sigma2 <- rep_len(sigma2_user, length(units))[i]
      }
      u$theta <- fitted$theta
      u$H <- NULL
      u
    })
    best$state <- score_prior_outer(best$hyper, full, fresh = TRUE)
  } else {
    best$state <- score_prior_outer(best$hyper, best$state$units, fresh = TRUE)
  }
  bounds_log$min_used <- exp(lo)
  bounds_log$max_used <- exp(hi)
  lower[free] <- pmin(lower[free], exp(lo))
  upper[free] <- pmax(upper[free], exp(hi))
  final_theta <- do.call(rbind, lapply(best$state$units, `[[`, "theta"))
  bounds_log$at_bound <- vapply(seq_len(m), function(j)
    any(final_theta[, j] <= lo[j] + 1e-6 * (hi[j] - lo[j]) |
        final_theta[, j] >= hi[j] - 1e-6 * (hi[j] - lo[j])), logical(1))
  units <- best$state$units
  mu <- mid + best$hyper$delta * s0
  s <- s0 * exp(best$hyper$logtau)
  result <- prior_result(best$state$units, build, S, Fmat, weights, lower, upper, free,
                         mu, s, best$hyper, best$state$score, trace, method, labels, level)
  result$bounds <- bounds_log
  result$precision <- precision_table(best$state$units, s,
                                      paste(bounds_log$class, bounds_log$pigment, sep = ":"),
                                      curvature, labels)

  # Uncertainty over the prior itself: after annealing, a Metropolis chain at
  # temperature 1 samples the prior settings in proportion to their marginal
  # likelihood (symmetric random-walk moves only). Interval draws then mix over
  # these priors, so the intervals carry the uncertainty in the prior that a
  # single annealed choice would hide.
  hyper_states <- list(list(mu = mu, s = s, units = best$state$units))
  hyper_weights <- 1
  if (uncertainty && anneal && hyper_draws > 0 && uncertainty_method == "laplace" && !anneal_shifts) {
    # One hyperparameter (the prior width): integrate over it on a grid instead
    # of sampling it, weighting each width by its marginal likelihood.
    grid <- seq(log(0.25), log(4), length.out = 13L)
    states <- lapply(grid, function(lt) {
      h <- best$hyper
      h$logtau <- lt
      st <- score_prior_outer(h, best$state$units)
      list(mu = mid + h$delta * s0, s = s0 * exp(lt), units = st$units, score = st$score)
    })
    sc <- vapply(states, `[[`, numeric(1), "score")
    w <- exp(sc - max(sc))
    keep <- w / sum(w) > 1e-3
    hyper_states <- states[keep]
    hyper_weights <- w[keep] / sum(w[keep])
    result$hyper_samples <- length(hyper_states)
  } else if (uncertainty && anneal && hyper_draws > 0 && uncertainty_method == "laplace") {
    reflect3 <- function(x, a, b) {
      x <- ifelse(x < a, 2 * a - x, x)
      ifelse(x > b, 2 * b - x, x)
    }
    hyper <- best$hyper
    current <- best$state
    hyper_states <- list()
    burn <- floor(hyper_draws / 4)
    for (it in seq_len(hyper_draws)) {
      proposal <- hyper
      if (anneal_shifts) {
        pick <- sample.int(m, min(m, sample.int(3L, 1L)))
        proposal$delta[pick] <- reflect3(proposal$delta[pick] +
                                           stats::rnorm(length(pick), 0, step / 2), -3, 3)
      }
      if (!anneal_shifts || stats::runif(1) < 0.25)
        proposal$logtau <- reflect3(proposal$logtau + stats::rnorm(1, 0, 0.15),
                                    log(0.25), log(4))
      candidate <- score_prior_outer(proposal, current$units)
      if (log(stats::runif(1)) < candidate$score - current$score) {
        hyper <- proposal
        current <- candidate
      }
      if (it > burn)
        hyper_states[[length(hyper_states) + 1L]] <- list(
          mu = mid + hyper$delta * s0, s = s0 * exp(hyper$logtau), units = current$units)
    }
    result$hyper_samples <- length(hyper_states)
  }
  if (uncertainty) {
    seeds <- sample.int(.Machine$integer.max, length(labels))
    per <- plapply(seq_along(best$state$units), function(i) {
      u <- best$state$units[[i]]
      set.seed(seeds[i])
      # Split the draws across the sampled priors (one prior without annealing).
      pick <- if (length(hyper_states) == 1L) rep(1L, ndraws)
              else sample.int(length(hyper_states), ndraws, replace = TRUE,
                              prob = if (length(hyper_weights) > 1L) hyper_weights else NULL)
      # Final-quality curvature for each prior's fit, shared between fits whose
      # ratios differ by less than 0.05 in log units.
      cache <- list(list(theta = u$theta, H = u$H))
      curvature_for <- function(th) {
        for (cv in cache) if (max(abs(cv$theta - th)) < 0.05) return(cv$H)
        H <- curvature_at(u, th, central = TRUE)$H
        cache[[length(cache) + 1L]] <<- list(theta = th, H = H)
        H
      }
      parts <- lapply(sort(unique(pick)), function(j) {
        h <- hyper_states[[j]]
        uj <- h$units[[i]]
        nj <- sum(pick == j)
        log_post <- function(th) {
          o <- objective(uj, th, h$mu, h$s, TRUE)
          list(lp = -o$f, grad = -o$g)
        }
        post <- curvature_for(uj$theta) / uj$sigma2 + diag(1 / h$s^2, m)
        d <- ratio_draws(uj$theta, post, log_post, lo, hi, max(nj, 10L), uncertainty_method,
                         floor = min(1 / h$s^2))
        keep <- if (uncertainty_method == "psis") resample_index(d$weights)[seq_len(nj)]
                else seq_len(nj)
        list(theta = d$theta[keep, , drop = FALSE], k = d$k, ess = d$ess,
             reflected = isTRUE(d$reflected))
      })
      theta <- do.call(rbind, lapply(parts, `[[`, "theta"))
      c(summarise_draws(u, theta),
        list(k = max(vapply(parts, `[[`, numeric(1), "k")),
             ess = sum(vapply(parts, `[[`, numeric(1), "ess")),
             reflected = any(vapply(parts, `[[`, logical(1), "reflected"))))
    })
    out <- assemble_draws(per)
    for (i in seq_along(per)) {
      u <- best$state$units[[i]]
      F <- build(u$theta)
      interval <- list(lower = F, upper = F, sd = 0 * F)
      interval$lower[free] <- per[[i]]$F_lower
      interval$upper[free] <- per[[i]]$F_upper
      interval$sd[free] <- per[[i]]$F_sd
      dimnames(interval$lower) <- dimnames(interval$upper) <- dimnames(interval$sd) <- dimnames(Fmat)
      if (length(per) == 1L) result[["F interval"]] <- interval
      else result[["F interval"]][[i]] <- interval
    }
    diag_k <- vapply(per, `[[`, numeric(1), "k")
    if (any(vapply(per, `[[`, logical(1), "reflected")))
      warning("The posterior presses on a ratio bound in some clusters; their interval draws ",
              "were reflected into the bounds (see the bounds table, or raise max_widen).")
    if (uncertainty_method == "psis" && any(diag_k > 0.7, na.rm = TRUE))
      warning("PSIS diagnostic k > 0.7 for some clusters; the importance weights are ",
              "unreliable there. Use uncertainty_method = \"laplace\".")
    result$uncertainty <- c(out, list(
      level = level, method = uncertainty_method, curvature = curvature, ndraws = ndraws,
      noise = noise_table(best$state$units),
      k = stats::setNames(diag_k, as.character(labels)),
      ess = stats::setNames(vapply(per, `[[`, numeric(1), "ess"), as.character(labels))))
  }
  result
}

# Point i of the Halton sequence in m dimensions (radical inverses in the
# first m primes).
halton_point <- function(i, m) {
  primes <- integer(0)
  k <- 2L
  while (length(primes) < m) {
    if (all(k %% primes[primes <= sqrt(k)] != 0L)) primes <- c(primes, k)
    k <- k + 1L
  }
  vapply(primes, function(b) {
    f <- 1
    r <- 0
    n <- i
    while (n > 0) {
      f <- f / b
      r <- r + f * (n %% b)
      n <- n %/% b
    }
    r
  }, numeric(1))
}

# Prior centre from an optional 'typical' column of the bounds table.
typical_centre <- function(tab, Fmat, free) table_column(tab, Fmat, free, "typical")

# A ratio matrix from an optional named column of the bounds table; zero
# where the table gives no positive value. NULL if the column is absent or
# empty for the free ratios.
table_column <- function(tab, Fmat, free, name) {
  tab <- as.data.frame(tab)
  col <- which(tolower(names(tab)) == tolower(name))
  if (!length(col)) return(NULL)
  centre <- 0 * Fmat
  active <- which(Fmat > 0, arr.ind = TRUE)
  for (r in seq_len(nrow(active))) {
    hit <- which(tab[, 1] == rownames(Fmat)[active[r, 1]] &
                 tab[, 2] == colnames(Fmat)[active[r, 2]])
    if (length(hit)) centre[active[r, 1], active[r, 2]] <- suppressWarnings(as.numeric(tab[hit[1], col]))
  }
  centre[!is.finite(centre)] <- 0
  if (!any(centre[free] > 0)) return(NULL)
  # Entries without a value fall back to the default (bound midpoint, or a
  # quarter of the log range for the width).
  attr(centre, "partial") <- TRUE
  centre
}

# Loss, gradient and abundances for a ratio matrix on one cluster.
pigment_evaluator <- function(S, weights, method, chunk_size) {
  if (method == "gpu") {
    if (!requireNamespace("reticulate", quietly = TRUE))
      stop("Install reticulate and configure a Python environment with numpy, scipy and cupy.")
    path <- system.file("python", package = "phytoclass", mustWork = TRUE)
    backend <- reticulate::import_from_path("phytoclass_gpu", path = path)
    Problem <- reticulate::py_get_attr(backend, "_Problem")
    # The cluster's data stay resident on the device across evaluations.
    problem <- reticulate::py_call(Problem, unname(S), as.array(unname(weights)),
                       getOption("phytoclass.gpu_dtype", "float64"),
                       getOption("phytoclass.gpu_device", "cuda"),
                       as.integer(chunk_size))
    return(function(F, collect = FALSE) {
      out <- problem$evaluate(unname(F), collect)
      list(loss = out[[1]], grad = as.matrix(out[[2]]),
           C = if (collect) as.matrix(out[[3]]) else NULL)
    })
  }
  observed <- t(sweep(S, 2L, weights, "*"))
  chunks <- seq.int(1L, nrow(S), by = chunk_size)
  function(F, collect = FALSE) {
    design <- t(sweep(F, 2L, weights, "*"))
    gram <- crossprod(design)
    loss <- 0
    gradient <- 0 * F
    C <- if (collect) matrix(0, nrow(S), nrow(F)) else NULL
    for (first in chunks) {
      rows <- seq.int(first, min(as.double(first) + chunk_size - 1, nrow(S)))
      coef <- pigment_coefficients(design, gram, observed[, rows, drop = FALSE])
      residual <- design %*% coef - observed[, rows, drop = FALSE]
      loss <- loss + sum(residual^2) / 2
      gradient <- gradient + tcrossprod(coef, residual)
      if (collect) C[rows, ] <- t(coef)
    }
    list(loss = loss, grad = sweep(gradient, 2L, weights, "*"), C = C)
  }
}

prior_result <- function(units, build, S, Fmat, weights, lower, upper, free, mu, s,
                         hyper, score, trace, method, labels, level = 0.6827) {
  z <- stats::qnorm((1 + level) / 2)
  C <- matrix(0, nrow(S), nrow(Fmat), dimnames = list(rownames(S), rownames(Fmat)))
  error <- S
  per <- lapply(units, function(u) {
    F <- build(u$theta)
    out <- u$eval(F, collect = TRUE)
    C[u$rows, ] <<- out$C
    error[u$rows, ] <<- S[u$rows, , drop = FALSE] - out$C %*% F
    lo <- hi <- F
    if (!is.null(u$post)) {
      sd <- sqrt(pmax(diag(solve(u$post)), 0))
      lo[free] <- exp(u$theta - z * sd)
      hi[free] <- exp(u$theta + z * sd)
    }
    dimnames(F) <- dimnames(lo) <- dimnames(hi) <- dimnames(Fmat)
    list(F = F, interval = list(lower = pmax(lo, lower), upper = pmin(hi, upper)))
  })
  names(per) <- as.character(labels)
  centre <- sd_log <- 0 * Fmat
  centre[free] <- exp(mu)
  sd_log[free] <- s
  single <- length(per) == 1L
  list("F matrix" = if (single) per[[1]]$F else lapply(per, `[[`, "F"),
       "F interval" = if (single) per[[1]]$interval else lapply(per, `[[`, "interval"),
       "Class abundances" = C, Error = error, RMSE = sqrt(mean(error^2)),
       prior = list(centre = centre, sd_log = sd_log, shift = hyper$delta,
                    width = exp(hyper$logtau)),
       sigma2 = stats::setNames(vapply(units, `[[`, numeric(1), "sigma2"),
                                as.character(labels)),
       score = score, trace = trace, weights = weights, method = method)
}

# Index of the classes in each of class_groups (a named list of class names).
class_group_index <- function(class_groups, classes) {
  if (is.null(class_groups) || !length(class_groups)) return(list())
  if (!is.list(class_groups) || is.null(names(class_groups)) || any(names(class_groups) == "") ||
      anyDuplicated(names(class_groups)))
    stop("class_groups must be a named list of class names, e.g. ",
         "list(Combined = c(\"Diatoms-2\", \"Haptophytes\")).")
  idx <- lapply(names(class_groups), function(g) {
    want <- as.character(class_groups[[g]])
    if (anyDuplicated(want)) {
      warning("class_groups$", g, ": repeated classes counted once: ",
              paste(unique(want[duplicated(want)]), collapse = ", "))
      want <- unique(want)
    }
    found <- match(want, classes)
    if (anyNA(found))
      warning("class_groups$", g, ": not in the fitted classes and ignored: ",
              paste(want[is.na(found)], collapse = ", "))
    found[!is.na(found)]
  })
  names(idx) <- names(class_groups)
  empty <- lengths(idx) == 0L
  if (any(empty)) warning("Dropping empty class_groups: ", paste(names(idx)[empty], collapse = ", "))
  idx[!empty]
}

# Sum and count over samples of the correlation between classes across draws
# (accumulated block by block, so memory does not grow with the number of
# samples). X has one row per (sample, class), samples varying fastest, and
# one column per draw.
draw_correlation <- function(X, nr, k) {
  Xc <- X - rowMeans(X)
  norm <- sqrt(rowSums(Xc^2))
  total <- count <- matrix(0, k, k)
  for (a in seq_len(k)) {
    ia <- (a - 1L) * nr + seq_len(nr)
    for (b in a:k) {
      ib <- (b - 1L) * nr + seq_len(nr)
      ok <- norm[ia] > 0 & norm[ib] > 0
      if (!any(ok)) next
      r <- rowSums(Xc[ia[ok], , drop = FALSE] * Xc[ib[ok], , drop = FALSE]) /
        (norm[ia[ok]] * norm[ib[ok]])
      total[a, b] <- total[b, a] <- sum(r)
      count[a, b] <- count[b, a] <- sum(ok)
    }
  }
  list(sum = total, n = count)
}

# Diagnostics of each cluster's posterior precision.
precision_table <- function(units, s, ratio_names, curvature, labels) {
  rows <- lapply(units, function(u) {
    post <- u$post
    e <- eigen(post, symmetric = TRUE)
    v <- e$vectors[, length(e$values)]
    lambda <- e$values[length(e$values)]
    data_part <- drop(crossprod(v, u$H %*% v)) / u$sigma2
    load <- order(-abs(v))
    load <- load[abs(v[load]) >= 0.3]
    data.frame(curvature = curvature,
               min_data_eigenvalue = if (is.null(u$H_min)) NA_real_ else u$H_min / u$sigma2,
               clipped = if (is.null(u$H_clipped)) NA_integer_ else as.integer(u$H_clipped),
               condition = max(e$values) / lambda,
               weakest_sd = 1 / sqrt(lambda),
               weakest_data_share = data_part / lambda,
               weakest_ratios = paste(ratio_names[load], collapse = ", "),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- as.character(labels)
  out
}
