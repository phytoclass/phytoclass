#' Compare sets of phytoplankton classes by marginal likelihood
#'
#' Fits each candidate set of classes with \code{fit_pigments_prior()}, using
#' the data preparation and weights of \code{simulated_annealing()}, and
#' ranks the sets by their approximate log marginal likelihood. All models share
#' one residual variance per cluster (from the unpenalised fit of the full class
#' set), so their likelihoods are on the same scale. The ratios are integrated
#' by Laplace's method; the per-sample abundances, which are profiled rather
#' than integrated, are charged a BIC penalty of half the log of the number of
#' pigments for each abundance. The comparison is approximate: in synthetic
#' tests it kept every class that was present, but kept an absent class in
#' three of five datasets, and its probabilities were overconfident. Treat it as
#' evidence for keeping a class rather than proof that a class is absent.
#'
#' @inheritParams simulated_annealing
#' @param models Named list of character vectors, each giving the classes
#'   (rows of \code{Fmat}) in one candidate model.
#' @return A data frame with one row per model, best first: number of classes
#'   and free ratios, log evidence, difference from the best, model probability
#'   (equal prior probabilities) and RMSE. The fits are attached as attribute
#'   \code{fits}.
#' @export
#'
#' @examples
#' \dontrun{
#' all_classes <- rownames(Fm)
#' compare_models(Sm, list(full = all_classes, no_Syn = setdiff(all_classes, "Syn")))
#' }
compare_models <- function(S, models, Fmat = NULL, user_defined_min_max = NULL,
                           do_matrix_checks = TRUE, clusters = NULL, prior_centre = NULL,
                           anneal = TRUE, niter = 100L, weighting = c("bounded", "estimate"),
                           weight.upper.bound = 30, tchla_weight = 1, weight_prior_n = 5,
                           method = c("varpro", "gpu"), cores = 1L, seed = 1L,
                           total_includes_dv = TRUE) {
  method <- match.arg(method)
  weighting <- match.arg(weighting)
  if (!is.list(models) || !length(models) || is.null(names(models)) ||
      any(!nzchar(names(models))) || anyDuplicated(names(models)))
    stop("models must be a named list of class-name vectors.")
  prep <- sa_new_prepare(S, Fmat, do_matrix_checks, clusters)
  unknown <- setdiff(unlist(models), rownames(prep$Fmat))
  if (length(unknown))
    stop("Classes not in Fmat (after matrix checks): ", paste(unknown, collapse = ", "))
  weights <- if (weighting == "bounded") {
    sa_new_weights(prep, weight.upper.bound, tchla_weight)
  } else {
    estimate_weights(prep, user_defined_min_max, prior_centre, method, weight.upper.bound,
                     weight_prior_n, seed, total_includes_dv, cores)
  }
  full <- fit_pigments_prior(prep$S_norm, prep$Fmat, user_defined_min_max,
                             clusters = prep$clusters, prior_centre = prior_centre,
                             do_matrix_checks = FALSE, method = method, weights = weights,
                             anneal = FALSE, seed = seed, total_includes_dv = total_includes_dv,
                             cores = cores)
  sigma2 <- full$sigma2
  p <- ncol(prep$S_norm)
  fits <- lapply(models, function(classes) {
    classes <- unique(classes)
    Fsub <- prep$Fmat[classes, , drop = FALSE]
    centre <- if (is.null(prior_centre)) NULL else as.matrix(prior_centre)[classes, , drop = FALSE]
    fit_pigments_prior(prep$S_norm, Fsub, user_defined_min_max, clusters = prep$clusters,
                       prior_centre = centre, do_matrix_checks = FALSE, method = method,
                       weights = weights, anneal = anneal, niter = niter, seed = seed,
                       total_includes_dv = total_includes_dv, cores = cores, sigma2 = sigma2)
  })
  k <- vapply(models, function(x) length(unique(x)), numeric(1))
  ratios <- vapply(fits, function(f) {
    sum(f$prior$sd_log > 0)
  }, numeric(1))
  evidence <- vapply(fits, `[[`, numeric(1), "score") - 0.5 * nrow(prep$S_norm) * k * log(p)
  delta <- evidence - max(evidence)
  out <- data.frame(model = names(models), classes = k, ratios = ratios,
                    log_evidence = evidence, delta = delta,
                    probability = exp(delta) / sum(exp(delta)),
                    RMSE = vapply(fits, `[[`, numeric(1), "RMSE"),
                    row.names = NULL, stringsAsFactors = FALSE)
  out <- out[order(-out$log_evidence), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "fits") <- fits
  out
}
