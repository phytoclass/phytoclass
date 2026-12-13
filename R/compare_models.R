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
#' @param prior_sd Optional per-ratio prior widths, as in
#'   \code{fit_pigments_prior()}.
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
                           total_includes_dv = TRUE, prior_sd = NULL) {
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
                     weight_prior_n, seed, total_includes_dv, cores, prior_sd = prior_sd)
  }
  full <- fit_pigments_prior(prep$S_norm, prep$Fmat, user_defined_min_max,
                             clusters = prep$clusters, prior_centre = prior_centre, prior_sd = prior_sd,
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
                       prior_centre = centre, prior_sd = prior_sd, do_matrix_checks = FALSE, method = method,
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

# Remove classes the data do not support. Classes whose mean share of Tchla
# in a quick fit is below `threshold` are tested one at a time, smallest
# first: a class is removed when the model without it has at least
# `min_evidence` more log evidence (the same evidence as compare_models()).
# Returns the classes to keep and a table of the tests.
screen_absent_groups <- function(prep, weights, user_defined_min_max, prior_centre, method,
                                 seed, total_includes_dv, cores, threshold, min_evidence,
                                 protect = character(0), prior_sd = NULL) {
  # protect: classes never flagged, named by class with the reason as value.
  S <- prep$S_norm
  p <- ncol(S)
  n <- nrow(S)
  fit_classes <- function(classes, sigma2 = NULL) {
    centre <- if (is.null(prior_centre)) NULL else as.matrix(prior_centre)[classes, , drop = FALSE]
    fit_pigments_prior(S, prep$Fmat[classes, , drop = FALSE], user_defined_min_max,
                       clusters = prep$clusters, prior_centre = centre, prior_sd = prior_sd,
                       do_matrix_checks = FALSE,
                       method = method, weights = weights, anneal = FALSE, seed = seed,
                       total_includes_dv = total_includes_dv, cores = cores, sigma2 = sigma2,
                       widen_bounds = FALSE)
  }
  penalty <- 0.5 * n * log(p)   # charged per class by compare_models()
  classes <- rownames(prep$Fmat)
  full <- fit_classes(classes)
  C <- as.matrix(full[["Class abundances"]])
  share <- colMeans(C / pmax(rowSums(C), .Machine$double.eps))
  small <- names(share)[share < threshold]
  small <- small[order(share[small])]
  kept <- intersect(small, names(protect))
  candidates <- setdiff(small, names(protect))
  ord <- c(kept, candidates)
  m <- length(ord)
  table <- data.frame(class = ord, mean_share = 100 * unname(share[ord]),
                      delta_log_evidence = rep(NA_real_, m), delta_fit = rep(NA_real_, m),
                      delta_penalty = rep(NA_real_, m), favours_removal = rep(FALSE, m),
                      removed = rep(FALSE, m),
                      note = c(unname(protect[kept]), rep("tested", length(candidates))),
                      stringsAsFactors = FALSE)
  rownames(table) <- NULL
  if (!length(candidates) || length(classes) < 2L) return(list(keep = classes, table = table))
  current <- classes
  current_fit <- fit_classes(current, full$sigma2)
  if (!is.finite(current_fit$score)) {
    table$note[table$class %in% candidates] <- "not tested: no evidence (every ratio fixed)"
    return(list(keep = classes, table = table))
  }
  # Classes are tested in turn, as if earlier flagged classes were removed.
  for (cand in candidates) {
    i <- which(table$class == cand)
    trial <- setdiff(current, cand)
    if (!length(trial)) next
    trial_fit <- fit_classes(trial, full$sigma2)
    if (!is.finite(trial_fit$score)) {
      table$note[i] <- "not tested: no evidence (every ratio fixed)"
      next
    }
    table$delta_fit[i] <- trial_fit$score - current_fit$score
    table$delta_penalty[i] <- penalty
    table$delta_log_evidence[i] <- table$delta_fit[i] + penalty
    if (table$delta_log_evidence[i] >= min_evidence) {
      table$favours_removal[i] <- TRUE
      current <- trial
      current_fit <- trial_fit
    }
  }
  list(keep = current, table = table)
}

# Classes with a marker pigment of their own (no other class in Fmat has it)
# measured above the detection limit in at least one sample, named by class,
# with the reason as value. Attribute "rare": for classes whose own markers are
# all detected in fewer than rare_fraction of samples, the marker seen most
# often and its number of samples.
detected_unique_markers <- function(S, Fmat, detection_limit = 0, rare_fraction = 0.1) {
  pigments <- setdiff(colnames(Fmat), c("Tchla", "tchla"))
  hits <- list()
  for (p in pigments) {
    owners <- rownames(Fmat)[Fmat[, p] > 0]
    if (length(owners) != 1L || !(p %in% colnames(S))) next
    dl <- if (!is.null(names(detection_limit))) {
      if (p %in% names(detection_limit)) detection_limit[[p]] else 0
    } else detection_limit[1]
    x <- S[, p]
    n_det <- sum(is.finite(x) & x > dl)
    if (n_det > 0L) hits[[length(hits) + 1L]] <- data.frame(class = owners, pigment = p, n = n_det,
                                                           stringsAsFactors = FALSE)
  }
  out <- character(0)
  rare <- data.frame(class = character(0), pigment = character(0), n = integer(0))
  if (!length(hits)) {
    attr(out, "rare") <- rare
    return(out)
  }
  hits <- do.call(rbind, hits)
  N <- nrow(S)
  for (g in unique(hits$class)) {
    h <- hits[hits$class == g, , drop = FALSE]
    is_rare <- h$n < rare_fraction * N
    out[g] <- paste(sprintf("kept: %s detected in %d of %d samples%s", h$pigment, h$n, N,
                            ifelse(is_rare, " (rare)", "")), collapse = "; ")
    if (all(is_rare)) {
      top <- which.max(h$n)
      rare <- rbind(rare, data.frame(class = g, pigment = h$pigment[top], n = h$n[top]))
    }
  }
  attr(out, "rare") <- rare
  out
}
