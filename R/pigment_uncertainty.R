# Posterior draws of the pigment ratios and the class-abundance uncertainty
# they imply. The ratio posterior is the Laplace approximation around the best
# fit, truncated to the ratio bounds, optionally corrected by Pareto-smoothed
# importance sampling (PSIS; Vehtari et al. 2024). Abundances for each draw are
# exact NNLS solutions refitted to the fitted pigments plus residual noise, so
# the intervals follow the bounded, non-negative model.

# Generalised Pareto fit of Zhang and Stephens (2009), with the weakly
# informative adjustment of Vehtari et al. (2024).
gpd_fit <- function(x) {
  x <- sort(x)
  n <- length(x)
  grid <- 30 + floor(sqrt(n))
  j <- seq_len(grid)
  first_quartile <- x[max(1L, floor(n / 4 + 0.5))]
  theta <- 1 / x[n] + (1 - sqrt(grid / (j - 0.5))) / 3 / first_quartile
  profile <- vapply(theta, function(t) {
    k <- mean(log1p(-t * x))
    log(-t / k) - k - 1
  }, numeric(1)) * n
  weights <- exp(profile - max(profile))
  weights <- weights / sum(weights)
  theta_hat <- sum(theta * weights)
  k <- mean(log1p(-theta_hat * x))
  sigma <- -k / theta_hat
  list(k = (k * n + 5) / (n + 10), sigma = sigma)
}

gpd_quantile <- function(p, k, sigma) {
  if (abs(k) < 1e-12) return(-sigma * log1p(-p))
  sigma * expm1(-k * log1p(-p)) / k
}

# Pareto-smoothed importance weights from log weights (-Inf allowed).
psis_weights <- function(log_w) {
  ok <- is.finite(log_w)
  if (sum(ok) < 10) stop("Too few usable posterior draws for importance sampling.")
  lw <- log_w[ok] - max(log_w[ok])
  n <- length(lw)
  tail_n <- ceiling(min(0.2 * n, 3 * sqrt(n)))
  ord <- order(lw)
  cutoff <- lw[ord[n - tail_n]]
  tail <- ord[(n - tail_n + 1):n]
  excess <- exp(lw[tail]) - exp(cutoff)
  k <- Inf
  if (length(unique(excess)) > 2L && all(is.finite(excess))) {
    fit <- gpd_fit(excess)
    k <- fit$k
    if (is.finite(k)) {
      smoothed <- gpd_quantile((seq_len(tail_n) - 0.5) / tail_n, fit$k, fit$sigma) + exp(cutoff)
      lw[tail] <- pmin(log(smoothed), 0)
    }
  }
  w <- numeric(length(log_w))
  w[ok] <- exp(lw)
  w <- w / sum(w)
  list(weights = w, k = k, ess = 1 / sum(w^2))
}

# Positive-definite version of a precision matrix: eigenvalues below the
# smallest prior precision are raised to it. A safeguard only: the data
# curvature is already clipped to be positive semi-definite before the prior
# precision is added.
pd_precision <- function(post, floor) {
  e <- eigen((post + t(post)) / 2, symmetric = TRUE)
  e$vectors %*% (pmax(e$values, floor) * t(e$vectors))
}

# Draws of the free log ratios for one cluster.
#   log_post(theta) returns list(lp, grad): log posterior up to a constant and
#   its gradient (only lp is used).
ratio_draws <- function(theta_hat, post, log_post, lo, hi, ndraws, method, floor) {
  m <- length(theta_hat)
  post <- pd_precision(post, floor)
  e <- eigen(post, symmetric = TRUE)
  root <- e$vectors %*% diag(1 / sqrt(e$values), m)      # Sigma^(1/2)
  Sigma <- root %*% t(root)
  inside <- function(th) all(th >= lo & th <= hi)
  if (method %in% c("psis", "laplace")) {
    # The posterior is truncated to the bounds, so the proposal is centred on
    # the Laplace approximation and truncated to the same box. Its normalising
    # constant is common to all draws and cancels in self-normalised importance
    # sampling.
    theta <- matrix(NA_real_, 0, m)
    log_q <- numeric(0)
    tries <- 0L
    while (nrow(theta) < ndraws && tries < 200L) {
      tries <- tries + 1L
      # Multivariate t (4 df): heavier tails than the Gaussian keep the
      # importance weights stable where the posterior is skewed.
      z <- matrix(stats::rnorm(ndraws * m), ndraws, m)
      if (method == "psis") z <- z / sqrt(stats::rchisq(ndraws, 4) / 4)
      cand <- sweep(z %*% t(root), 2L, theta_hat, "+")
      ok <- apply(cand, 1L, inside)
      theta <- rbind(theta, cand[ok, , drop = FALSE])
      log_q <- c(log_q, -(4 + m) / 2 * log1p(rowSums(z[ok, , drop = FALSE]^2) / 4))
    }
    if (nrow(theta) < ndraws) {
      # The mode presses on a bound: reflect Gaussian draws back into the box.
      z <- matrix(stats::rnorm(ndraws * m), ndraws, m)
      cand <- sweep(z %*% t(root), 2L, theta_hat, "+")
      span <- hi - lo
      cand <- t(apply(cand, 1L, function(th) {
        u <- (th - lo) %% (2 * span)
        lo + ifelse(u > span, 2 * span - u, u)
      }))
      return(list(theta = cand, weights = rep(1 / ndraws, ndraws), k = NA_real_,
                  ess = NA_real_, acceptance = NA_real_, reflected = TRUE))
    }
    theta <- theta[seq_len(ndraws), , drop = FALSE]
    log_q <- log_q[seq_len(ndraws)]
    if (method == "laplace") {
      return(list(theta = theta, weights = rep(1 / ndraws, ndraws), k = NA_real_,
                  ess = NA_real_, acceptance = NA_real_))
    }
    log_p <- vapply(seq_len(ndraws), function(d) log_post(theta[d, ])$lp, numeric(1))
    imp <- psis_weights(log_p - log_q)
    return(list(theta = theta, weights = imp$weights, k = imp$k, ess = imp$ess,
                acceptance = NA_real_))
  }
  stop("Unknown uncertainty method.")
}

MASS_ginv <- function(X) {
  s <- svd(X)
  keep <- s$d > max(dim(X)) * max(s$d) * .Machine$double.eps
  s$v[, keep, drop = FALSE] %*% (t(s$u[, keep, drop = FALSE]) / s$d[keep])
}

# Systematic resampling to equally weighted draws.
resample_index <- function(w) {
  n <- length(w)
  u <- (stats::runif(1) + seq_len(n) - 1) / n
  pmin(findInterval(u, cumsum(w)) + 1L, n)
}

# Row-wise quantiles, mean and sd of a matrix (rows = quantities, columns = draws).
row_summary <- function(X, probs) {
  D <- ncol(X)
  sorted <- matrix(X[order(row(X), X)], nrow = D)
  q <- vapply(probs, function(p) {
    h <- (D - 1) * p + 1
    lo <- floor(h)
    hi <- min(lo + 1L, D)
    sorted[lo, ] + (h - lo) * (sorted[hi, ] - sorted[lo, ])
  }, numeric(nrow(X)))
  mu <- rowMeans(X)
  # Two-pass standard deviation (no cancellation for nearly constant rows).
  list(q = matrix(q, nrow(X)), mean = mu,
       sd = sqrt(rowSums((X - mu)^2) / max(D - 1L, 1L)))
}
