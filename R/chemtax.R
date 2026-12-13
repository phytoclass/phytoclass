#' CHEMTAX-style factorisation for comparison
#'
#' A re-implementation of the CHEMTAX approach (Mackey et al. 1996) with the
#' randomised seeds of Wright et al. (2009), for comparison with
#' \code{simulated_annealing_old()} and \code{simulated_annealing()} on the same
#' data and weights. Pigment ratios start from a seed ratio matrix and are
#' improved by steepest descent on the weighted residuals, with class
#' abundances fitted by non-negative least squares at every step. Each ratio may
#' move within a factor \code{ratio_limit} of its seed value (a CHEMTAX ratio
#' limit of 500% is \code{ratio_limit = 5}). \code{n_runs} starts are made from
#' copies of the seed randomised by up to \code{spread} (the first is the seed
#' itself), and the ratio matrices of the \code{keep} best runs are averaged.
#'
#' Samples are normalised to unit row sum and weighted as in
#' \code{simulated_annealing_old()}: inverse column means capped at
#' \code{weight.upper.bound}, with Tchla at \code{tchla_weight}. Class
#' abundances are scaled so that each sample's classes sum to its Tchla; a DV
#' chl a carrier (Prochlorococcus) is set to the measured DV chl a, as in the
#' other functions.
#'
#' The result depends on the seed. Without literature seed ratios, the default
#' seed is the geometric midpoint of each min/max range; in synthetic tests with
#' seeds drawn independently of the true ratios, CHEMTAX recovered class
#' fractions less accurately than \code{simulated_annealing()}, and on real
#' data different seeds gave very different results.
#'
#' @inheritParams simulated_annealing
#' @param seed_ratios Seed ratio matrix (classes x pigments, with the row and
#'   column names of \code{Fmat}), or NULL for the geometric midpoint of each
#'   min/max range. Only pigments present in \code{Fmat} are used.
#' @param ratio_limit Each ratio stays within \code{seed / ratio_limit} and
#'   \code{seed * ratio_limit}.
#' @param n_runs,keep,spread Number of randomised starts, number of best runs
#'   averaged, and the relative spread of the randomisation (0.35 = +-35%).
#' @param optimizer \code{"descent"} (steepest descent, as in CHEMTAX) or
#'   \code{"lbfgs"} (faster, same objective and limits).
#' @param maxit Iterations per run.
#' @return A list with \code{F matrix} (averaged ratios), \code{RMSE} (as in
#'   \code{simulated_annealing_old()}), \code{Weighted RMSE}, \code{Class
#'   abundances}, \code{Figure}, \code{MAE}, \code{Error}, \code{weights},
#'   \code{seed ratios}, \code{limits} (lower and upper ratio limits) and
#'   \code{runs} (loss and iterations of every run, and which were averaged).
#' @export
#'
#' @examples
#' \dontrun{
#' res <- chemtax(Sm)
#' res[["Class abundances"]]
#' }
chemtax <- function(S, Fmat = NULL, seed_ratios = NULL, user_defined_min_max = NULL,
                    do_matrix_checks = TRUE, ratio_limit = 5, n_runs = 60L, keep = 6L,
                    spread = 0.35, optimizer = c("descent", "lbfgs"), maxit = 1000L,
                    weight.upper.bound = 30, tchla_weight = 1, total_includes_dv = TRUE,
                    seed = 1L, verbose = FALSE) {
  optimizer <- match.arg(optimizer)
  if (!is.numeric(ratio_limit) || length(ratio_limit) != 1L || ratio_limit <= 1)
    stop("ratio_limit must be a number greater than 1.")
  if (!is.numeric(spread) || length(spread) != 1L || spread < 0 || spread >= 1)
    stop("spread must be between 0 and 1.")
  n_runs <- as.integer(n_runs)
  keep <- as.integer(keep)
  if (is.na(n_runs) || n_runs < 1L || is.na(keep) || keep < 1L || keep > n_runs)
    stop("Need 1 <= keep <= n_runs.")
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    if (had_seed) saved_seed <- get(".Random.seed", .GlobalEnv)
    on.exit(if (had_seed) assign(".Random.seed", saved_seed, .GlobalEnv)
            else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
              rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }
  prep <- sa_new_prepare(S, Fmat, do_matrix_checks, NULL)
  weights <- sa_new_weights(prep, weight.upper.bound, tchla_weight)
  panel <- pigment_panel(prep$S_norm, prep$Fmat, FALSE, user_defined_min_max, FALSE,
                         total_includes_dv, weights)
  Fmat <- panel$Fmat
  lower <- panel$lower
  upper <- panel$upper
  free <- which(upper > lower)
  base <- lower
  if (is.null(seed_ratios)) {
    seedF <- lower
    seedF[free] <- sqrt(pmax(lower[free], 1e-3 * upper[free]) * upper[free])
  } else {
    seed_ratios <- as.matrix(seed_ratios)
    if (is.null(dimnames(seed_ratios)) ||
        !all(rownames(Fmat) %in% rownames(seed_ratios)) ||
        !all(colnames(Fmat) %in% colnames(seed_ratios)))
      stop("seed_ratios needs the class and pigment names of Fmat.")
    seedF <- seed_ratios[rownames(Fmat), colnames(Fmat), drop = FALSE]
    if (any(!is.finite(seedF[free])) || any(seedF[free] <= 0))
      stop("seed_ratios must be positive for every free ratio.")
    seedF[-free] <- lower[-free]
  }
  lo <- log(seedF[free] / ratio_limit)
  hi <- log(seedF[free] * ratio_limit)
  build <- function(theta) {
    F <- base
    F[free] <- exp(theta)
    F
  }
  ev <- pigment_evaluator(prep$S_norm, weights, "varpro", 4096L)
  run_descent <- function(theta) {
    f <- ev(build(theta))
    eta <- 0.1
    it <- 0L
    history <- f$loss
    while (it < maxit && eta > 1e-7) {
      it <- it + 1L
      g <- f$grad[free] * exp(theta)            # gradient in log-ratio space
      if (all(g == 0)) break
      candidate <- pmin(pmax(theta - eta * g / max(abs(g)), lo), hi)
      fc <- ev(build(candidate))
      if (fc$loss < f$loss) {
        theta <- candidate
        f <- fc
        eta <- min(eta * 1.5, 1)
        history <- c(history, f$loss)
        n <- length(history)
        if (n > 20 && (history[n - 20] - history[n]) / history[n] < 1e-7) break
      } else {
        eta <- eta / 2
      }
    }
    list(theta = theta, loss = f$loss, iterations = it)
  }
  run_lbfgs <- function(theta) {
    last <- NULL
    cached <- function(t) {
      if (is.null(last) || !identical(last$t, t)) {
        out <- ev(build(t))
        last <<- list(t = t, f = out$loss, g = out$grad[free] * exp(t))
      }
      last
    }
    o <- stats::optim(theta, function(t) cached(t)$f, function(t) cached(t)$g,
                      method = "L-BFGS-B", lower = lo, upper = hi,
                      control = list(maxit = maxit))
    list(theta = o$par, loss = o$value, iterations = o$counts[[1]])
  }
  centre <- log(seedF[free])
  runs <- lapply(seq_len(n_runs), function(r) {
    start <- if (r == 1L) centre
             else pmin(pmax(centre + log(stats::runif(length(centre), 1 - spread, 1 + spread)), lo), hi)
    out <- if (length(free)) {
      if (optimizer == "descent") run_descent(start) else run_lbfgs(start)
    } else list(theta = numeric(0), loss = ev(base)$loss, iterations = 0L)
    if (verbose && r %% 10L == 0L) message(sprintf("run %d of %d", r, n_runs))
    out
  })
  losses <- vapply(runs, `[[`, numeric(1), "loss")
  best <- order(losses)[seq_len(keep)]
  Fbar <- Reduce(`+`, lapply(runs[best], function(r) build(r$theta))) / keep
  dimnames(Fbar) <- dimnames(Fmat)
  final <- ev(Fbar, collect = TRUE)
  C <- final$C
  error <- prep$S_norm - C %*% Fbar
  colnames(error) <- colnames(Fmat)
  rownames(error) <- rownames(prep$S)

  S_chl <- prep$S_chl
  dv_col <- which(tolower(colnames(prep$S)) %in% c("dvchl", "dvchla", "dv_chla"))
  dv_class <- if (length(dv_col) == 1L) which(Fmat[, dv_col] > 0) else integer(0)
  if (length(dv_class)) {
    dv <- prep$S[, dv_col]
    target <- if (total_includes_dv) pmax(S_chl - dv, 0) else S_chl
    others <- C[, -dv_class, drop = FALSE]
    total <- rowSums(others)
    total[total == 0] <- 1
    C[, -dv_class] <- others / total * target
    C[, dv_class] <- dv / length(dv_class)
  } else {
    total <- rowSums(C)
    total[total == 0] <- 1
    C <- C / total * S_chl
  }
  colnames(C) <- rownames(Fmat)
  rownames(C) <- rownames(prep$S)
  abundances <- as.data.frame(C)
  limits <- data.frame(class = rownames(Fmat)[row(Fmat)[free]],
                       pigment = colnames(Fmat)[col(Fmat)[free]],
                       seed = seedF[free], lower = exp(lo), upper = exp(hi),
                       estimate = Fbar[free], at_limit = Fbar[free] <= exp(lo) * (1 + 1e-6) |
                         Fbar[free] >= exp(hi) * (1 - 1e-6), stringsAsFactors = FALSE)
  list(
    "F matrix" = Fbar,
    "RMSE" = sqrt(mean(error^2)),
    "Weighted RMSE" = sqrt(mean(sweep(error, 2L, weights[colnames(error)], "*")^2)),
    "Class abundances" = abundances,
    "Figure" = phyto_figure(abundances),
    "MAE" = colMeans(abs(error)),
    "Error" = as.data.frame(error),
    "weights" = weights,
    "seed ratios" = seedF,
    "limits" = limits,
    "runs" = data.frame(run = seq_len(n_runs), loss = losses,
                        iterations = vapply(runs, `[[`, numeric(1), "iterations"),
                        averaged = seq_len(n_runs) %in% best)
  )
}
