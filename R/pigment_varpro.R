# One Gram matrix per ratio candidate, shared across samples and chunks.
pigment_coefficients <- function(design, gram, observed) {
  rhs <- crossprod(design, observed)
  if (ncol(design) == 1L) return(pmax(rhs / gram[1L], 0))
  coefficients <- tryCatch(
    as.matrix(RcppML::nnls(gram, rhs, cd_maxit = 1000L, cd_tol = 1e-12)),
    error = function(e) matrix(NA_real_, nrow(rhs), ncol(rhs)))
  # Check the NNLS optimality conditions. Correlated pigment profiles can
  # defeat a normal-equations solve; refit affected samples on the design.
  dual <- gram %*% coefficients - rhs
  # Scale each sample independently, including trace concentrations.
  arhs <- abs(rhs)
  tolerance <- 1e-8 * pmax(arhs[cbind(max.col(t(arhs), ties.method = "first"), seq_len(ncol(arhs)))],
                           .Machine$double.xmin)
  violation <- abs(dual)
  inactive <- !(coefficients > 0)
  inactive[is.na(inactive)] <- FALSE
  violation[inactive] <- pmax(-dual[inactive], 0)
  bad <- colSums(!is.finite(coefficients) | coefficients < 0 | !is.finite(dual) |
                   violation > rep(tolerance, each = nrow(violation))) > 0
  bad[is.na(bad)] <- TRUE
  for (j in which(bad)) {
    refit <- nnls::nnls(design, observed[, j])
    if (refit$mode != 1L) stop("NNLS failed its active-set solve.")
    coefficients[, j] <- refit$x
  }
  coefficients
}

pigment_varpro <- function(S, weights, lower, upper, initial, maxit, chunk_size) {
  free <- which(upper > lower)
  span <- upper[free] - lower[free]
  chunks <- seq.int(1L, nrow(S), by = chunk_size)
  evaluate <- function(par, collect = FALSE) {
    F <- lower
    F[free] <- lower[free] + span * par
    design <- t(sweep(F, 2L, weights, "*"))
    gram <- crossprod(design)
    gradient <- 0 * F
    loss <- 0
    C <- if (collect) matrix(0, nrow(S), nrow(F)) else NULL
    for (first in chunks) {
      rows <- seq.int(first, min(as.double(first) + chunk_size - 1, nrow(S)))
      obs <- t(sweep(S[rows, , drop = FALSE], 2L, weights, "*"))
      coef <- pigment_coefficients(design, gram, obs)
      residual <- design %*% coef - obs
      loss <- loss + sum(residual^2) / 2
      if (collect) C[rows, ] <- t(coef)
      else gradient <- gradient + tcrossprod(coef, residual)
    }
    list(loss = loss, gradient = sweep(gradient, 2L, weights, "*")[free] * span,
         C = C, F = F)
  }
  par <- (initial[free] - lower[free]) / span
  status <- 0L
  message <- "All ratios fixed"
  if (length(free)) {
    last_par <- last <- NULL
    cached <- function(p) {
      if (!identical(last_par, p)) {
        last <<- evaluate(p)
        last_par <<- p
      }
      last
    }
    # Normalize objective scale without changing the estimator.
    scale <- sum(vapply(chunks, function(first) {
      rows <- seq.int(first, min(as.double(first) + chunk_size - 1, nrow(S)))
      sum(colSums(S[rows, , drop = FALSE]^2) * weights^2)
    }, numeric(1)))
    if (scale == 0) return(c(evaluate(par, TRUE),
                             list(converged = TRUE, message = "Zero observations")))
    opt <- stats::optim(par, function(p) cached(p)$loss / scale,
                        function(p) cached(p)$gradient / scale,
                        method = "L-BFGS-B", lower = 0, upper = 1,
                        control = list(maxit = maxit, factr = 100, pgtol = 1e-9))
    par <- opt$par
    status <- opt$convergence
    message <- opt$message
  }
  c(evaluate(par, TRUE), list(converged = status == 0L, message = message))
}
