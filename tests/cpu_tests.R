library(phytoclass)
# Recovery with pure and mixed samples. The class-specific pigment ratios are free.
F <- rbind(A = c(0.35, 0, 1), B = c(0, 0.8, 1))
colnames(F) <- c("p", "q", "Tchla")
C <- rbind(c(0,0),c(2,0),c(0,1.3),c(1,1),c(.3,.2))
S <- C %*% F
b <- data.frame(class=c("A","B","A","B"), pigment=c("p","q","Tchla","Tchla"),
                low=c(.1,.2,1,1), high=c(.9,1.1,1,1))
set.seed(37)
old <- .Random.seed
fit <- fit_pigments(S, F, b, weights=c(Tchla=2, q=3, p=1), n_starts=2, chunk_size=2)
stopifnot(identical(old, .Random.seed), max(abs(fit[["F matrix"]] - F)) < 1e-5,
          max(abs(fit[["Class abundances"]] - C)) < 1e-5, fit$objective < 1e-10,
          max(abs(fit$Error - (S - fit[["Class abundances"]] %*% fit[["F matrix"]]))) == 0)
single <- fit_pigments(S[,c(3,1),drop=FALSE], F[1,c(1,3),drop=FALSE],
                       b[b$class=="A",], n_starts=1)
stopifnot(all(is.finite(single$Error)), ncol(single[["Class abundances"]])==1)
# Fixed and rank-deficient dictionary with several valid allocations.
dup <- rbind(A=c(p=1,Tchla=1), B=c(p=1,Tchla=1))
bd <- data.frame(k=c("A","B","A","B"), p=c("p","p","Tchla","Tchla"), l=1,u=1)
dd <- rbind(c(2,2), c(0,0))
colnames(dd) <- colnames(dup)
fixed <- fit_pigments(dd, dup, bd, n_starts=3)
stopifnot(nrow(fixed$starts)==1L, fixed$objective < 1e-15)
# Finite-difference the reduced objective with a nonuniform weight vector.
lo <- hi <- F
lo[1,1] <- .1
hi[1,1] <- .9
eval_fit <- function(x) {
  f <- F
  f[1,1] <- x
  w <- c(1,3,2)
  design <- t(sweep(f,2,w,"*"))
  y <- t(sweep(S,2,w,"*"))
  coef <- phytoclass:::pigment_coefficients(design,crossprod(design),y)
  rr <- design %*% coef - y
  c(obj=sum(rr^2)/2, grad=tcrossprod(coef,rr)[1,1]*w[1])
}
stopifnot(abs((eval_fit(.4+1e-6)[1]-eval_fit(.4-1e-6)[1])/2e-6-eval_fit(.4)[2]) < 1e-7)
# Package data and the two DV accounting choices.
for (inclusive in c(TRUE,FALSE)) {
  fit <- suppressWarnings(fit_pigments(Sp,Fp,total_includes_dv=inclusive,n_starts=1,maxit=4))
  stopifnot(is.finite(fit$objective), fit[["F matrix"]]["Pro","Tchla"]==as.numeric(inclusive))
}

auto <- suppressWarnings(fit_pigments(Sp, n_starts=1, maxit=3))
stopifnot("Pro" %in% rownames(auto[["F matrix"]]), auto[["F matrix"]]["Pro","Tchla"]==1)

# fit_pigments_prior: shared prior across clusters, RNG preserved, intervals.
set.seed(11)
Fp2 <- rbind(A = c(p = .35, q = 0, r = .2, Tchla = 1), B = c(p = 0, q = .8, r = .1, Tchla = 1))
bp <- data.frame(k = c("A","A","B","B","A","B"), p = c("p","r","q","r","Tchla","Tchla"),
                 l = c(.1,.05,.2,.02,1,1), u = c(.9,.6,1.1,.4,1,1))
Cp <- matrix(rgamma(80, 1), 40, 2)
Sp2 <- Cp %*% Fp2 * exp(rnorm(160, 0, .03))
colnames(Sp2) <- colnames(Fp2)
cl <- rep(1:2, each = 20)
old <- .Random.seed
pf <- fit_pigments_prior(Sp2, Fp2, bp, clusters = cl, niter = 15)
stopifnot(identical(old, .Random.seed), is.list(pf[["F matrix"]]), length(pf[["F matrix"]]) == 2L,
          all(is.finite(pf[["Class abundances"]])), nrow(pf$trace) == 15L,
          all(pf[["F matrix"]][[1]] >= pf[["F interval"]][[1]]$lower - 1e-12),
          all(pf[["F matrix"]][[1]] <= pf[["F interval"]][[1]]$upper + 1e-12),
          max(abs(pf$Error - (Sp2 - rbind(pf[["Class abundances"]][1:20, ] %*% pf[["F matrix"]][[1]],
                                         pf[["Class abundances"]][21:40, ] %*% pf[["F matrix"]][[2]])))) < 1e-10,
          max(abs(pf[["Class abundances"]] / rowSums(pf[["Class abundances"]]) - Cp / rowSums(Cp))) < .05)
single <- fit_pigments_prior(Sp2, Fp2, bp, niter = 15)
# Annealing runs for a single cluster too, over the prior width only.
stopifnot(!is.null(single$trace), is.matrix(single[["F matrix"]]), all(single$prior$shift == 0))
centred <- fit_pigments_prior(Sp2, Fp2, bp, prior_centre = Fp2)
stopifnot(abs(centred$prior$centre["A", "p"] - .35) < 1e-12)

# simulated_annealing_new: output structure and Tchla closure.
old <- .Random.seed
sa_new <- simulated_annealing_new(Sm, verbose = FALSE)
stopifnot(identical(old, .Random.seed),
          all(c("F matrix", "RMSE", "condition number", "Class abundances", "Figure",
                "MAE", "Error") %in% names(sa_new)),
          is.data.frame(sa_new[["Class abundances"]]),
          max(abs(rowSums(sa_new[["Class abundances"]]) - Sm[, "Tchla"])) < 1e-10,
          inherits(sa_new$Figure, "ggplot"))

# ---- 2.3.1.9007 features -------------------------------------------------
# Uncertainty: intervals bracket the point estimate, both methods run, RNG kept.
old <- .Random.seed
u <- simulated_annealing_new(Sm, verbose = FALSE, uncertainty = TRUE, ndraws = 300)
stopifnot(identical(old, .Random.seed),
          all(c("Class abundances lower", "Class abundances upper", "uncertainty") %in% names(u)),
          all(as.matrix(u[["Class abundances"]]) >= as.matrix(u[["Class abundances lower"]]) - 1e-9),
          all(as.matrix(u[["Class abundances"]]) <= as.matrix(u[["Class abundances upper"]]) + 1e-9),
          all(u$uncertainty$sd >= 0), u$uncertainty$method == "laplace")
up <- suppressWarnings(simulated_annealing_new(Sm, verbose = FALSE, uncertainty = TRUE,
                                               uncertainty_method = "psis", ndraws = 300))
stopifnot(is.finite(up$uncertainty$k), up$uncertainty$ess > 1)
# Coverage on a model-generated dataset: most true abundances inside 95% intervals.
set.seed(3)
Ft <- rbind(A = c(p = .35, q = 0, r = .2, Tchla = 1), B = c(p = 0, q = .8, r = .1, Tchla = 1))
bt <- data.frame(k = c("A","A","B","B","A","B"), p = c("p","r","q","r","Tchla","Tchla"),
                 l = c(.1,.05,.2,.02,1,1), u = c(.9,.6,1.1,.4,1,1))
Ct <- matrix(rexp(120, 1), 60, 2)
St <- Ct %*% Ft + matrix(rnorm(240, 0, .01), 60); St[St < 0] <- 0; colnames(St) <- colnames(Ft)
ft <- fit_pigments_prior(St, Ft, bt, weights = rep(1, 4), uncertainty = TRUE, ndraws = 400, level = 0.95)
stopifnot(mean(Ct >= ft$uncertainty$lower & Ct <= ft$uncertainty$upper) > 0.8)

# Prochlorococcus: class Chl a equals measured DV chl a; totals equal Tchla.
p <- simulated_annealing_new(Sp, verbose = FALSE)
stopifnot(max(abs(p[["Class abundances"]][, "Pro"] - Sp[, "Dvchla"])) < 1e-12,
          max(abs(rowSums(p[["Class abundances"]]) - Sp[, "Tchla"])) < 1e-10)

# Learned weights: positive, finite, named, and the fit runs with them.
e <- simulated_annealing_new(Sm, verbose = FALSE, weighting = "estimate")
stopifnot(all(is.finite(e$weights) & e$weights > 0), !is.null(names(e$weights)))

# A 'typical' column in the bounds table sets the prior centre.
tt <- bt
tt$typical <- c(.5, NA, .4, NA, 1, 1)
fc <- fit_pigments_prior(St, Ft, tt, weights = rep(1, 4))
stopifnot(abs(fc$prior$centre["A", "p"] - .5) < 1e-12, abs(fc$prior$centre["B", "q"] - .4) < 1e-12,
          abs(fc$prior$centre["A", "r"] - sqrt(.05 * .6)) < 1e-12)

# Parallel clusters give the same answer as serial ones.
if (.Platform$OS.type != "windows") {
  cl3 <- rep(1:3, length.out = nrow(Sm))
  a1 <- simulated_annealing_new(Sm, clusters = cl3, niter = 5, verbose = FALSE, cores = 1)
  a2 <- simulated_annealing_new(Sm, clusters = cl3, niter = 5, verbose = FALSE, cores = 2)
  stopifnot(max(abs(as.matrix(a1[["Class abundances"]]) - as.matrix(a2[["Class abundances"]]))) < 1e-12)
}

# compare_models: ranks models, probabilities sum to one, a present class is kept.
set.seed(4)
C3 <- matrix(rexp(150, 1), 50, 3)
F3 <- rbind(A = c(p = .35, q = 0, s = 0, Tchla = 1), B = c(p = 0, q = .8, s = 0, Tchla = 1),
            D = c(p = 0, q = .3, s = .5, Tchla = 1))
S3 <- C3 %*% F3 * exp(matrix(rnorm(200, 0, .03), 50)); colnames(S3) <- colnames(F3)
b3 <- data.frame(k = c("A","B","D","D","A","B","D"), p = c("p","q","q","s","Tchla","Tchla","Tchla"),
                 l = c(.1,.2,.1,.2,1,1,1), u = c(.9,1.1,.6,.9,1,1,1))
cm <- compare_models(S3, list(all = c("A","B","D"), no_D = c("A","B")), F3, b3,
                     do_matrix_checks = FALSE)
stopifnot(cm$model[1] == "all", abs(sum(cm$probability) - 1) < 1e-12, !is.null(attr(cm, "fits")))

# ---- 2.3.1.9009 features -------------------------------------------------
# Bound widening: a true ratio far above its maximum is reached by widening,
# and the widened fit explains the data better.
set.seed(21)
Fw <- rbind(A = c(p = 1.2, q = 0, Tchla = 1), B = c(p = 0, q = .5, Tchla = 1))
bw <- data.frame(k = c("A","B","A","B"), p = c("p","q","Tchla","Tchla"),
                 l = c(.1,.2,1,1), u = c(.4,.9,1,1))
Cw <- matrix(rexp(80, 1), 40, 2)
Sw <- Cw %*% Fw * exp(matrix(rnorm(120, 0, .02), 40)); colnames(Sw) <- colnames(Fw)
fw0 <- fit_pigments_prior(Sw, Fw, bw, weights = rep(1, 3), widen_bounds = FALSE, niter = 10)
fw1 <- fit_pigments_prior(Sw, Fw, bw, weights = rep(1, 3), niter = 10)
stopifnot(fw1$bounds$widened[fw1$bounds$class == "A"] >= 1,
          fw1[["F matrix"]]["A", "p"] > 0.4, fw1$RMSE < fw0$RMSE,
          fw1$bounds$max[fw1$bounds$class == "A"] == 0.4)
# No widening when the bounds already contain the answer.
stopifnot(all(fit_pigments_prior(St, Ft, bt, weights = rep(1, 4), niter = 10)$bounds$widened == 0))
# Intervals mix over priors after annealing: a weighted grid over the width for
# one cluster, Metropolis samples of the prior settings with several clusters.
uh <- fit_pigments_prior(St, Ft, bt, weights = rep(1, 4), niter = 10, uncertainty = TRUE,
                         ndraws = 200, hyper_draws = 40)
stopifnot(uh$hyper_samples >= 1, uh$hyper_samples <= 13,
          all(uh$uncertainty$upper >= uh$uncertainty$lower))
uh2 <- fit_pigments_prior(rbind(St, St * 1.1), Ft, bt, clusters = rep(1:2, each = nrow(St)),
                          weights = rep(1, 4), niter = 10, uncertainty = TRUE, ndraws = 200,
                          hyper_draws = 40)
stopifnot(uh2$hyper_samples == 30)

# 2.3.1.9010: weighted RMSE reported alongside the unweighted one
wr <- simulated_annealing_new(Sm, anneal = FALSE, verbose = FALSE)
stopifnot(abs(wr[["Weighted RMSE"]] - sqrt(mean(sweep(as.matrix(wr$Error), 2, wr$weights[colnames(wr$Error)], "*")^2))) < 1e-12,
          wr[["Weighted RMSE"]] > wr$RMSE)

# 2.3.1.9010: prior searched on a subsample of large clusters, then all samples refitted
set.seed(3)
Sbig <- do.call(rbind, replicate(4, St * exp(matrix(rnorm(length(St), 0, 0.02), nrow(St))), simplify = FALSE))
fs <- fit_pigments_prior(Sbig, Ft, bt, weights = rep(1, 4), niter = 10, anneal_subsample = 30)
ff <- fit_pigments_prior(Sbig, Ft, bt, weights = rep(1, 4), niter = 10, anneal_subsample = Inf)
stopifnot(nrow(fs[["Class abundances"]]) == nrow(Sbig),
          max(abs(as.matrix(fs[["F matrix"]]) - as.matrix(ff[["F matrix"]]))) < 0.05)

# 2.3.1.9013: CHEMTAX-style comparison method
ct <- chemtax(Sm, n_runs = 6, keep = 2, maxit = 200)
stopifnot(abs(rowSums(ct[["Class abundances"]]) - Sm$Tchla) < 1e-8,
          all(ct$limits$estimate >= ct$limits$lower * (1 - 1e-9) & ct$limits$estimate <= ct$limits$upper * (1 + 1e-9)),
          sum(ct$runs$averaged) == 2, is.finite(ct[["Weighted RMSE"]]))
# a seed equal to the truth on exact data is recovered
Ftrue <- rbind(A = c(p = .35, q = 0, r = .2, Tchla = 1), B = c(p = 0, q = .8, r = .1, Tchla = 1))
Cx <- matrix(rgamma(80, 1), 40); Sx <- Cx %*% Ftrue; colnames(Sx) <- colnames(Ftrue)
bx <- data.frame(k = c("A","A","B","B","A","B"), p = c("p","r","q","r","Tchla","Tchla"),
                 min = c(.1,.05,.2,.02,1,1), max = c(.9,.6,1.1,.4,1,1))
cx <- chemtax(Sx, (Ftrue > 0) * 1, seed_ratios = Ftrue, user_defined_min_max = bx, do_matrix_checks = FALSE,
              n_runs = 4, keep = 1, optimizer = "lbfgs")
stopifnot(max(abs(cx[["F matrix"]] - Ftrue)) < 1e-3)
ctp <- chemtax(Sp, n_runs = 4, keep = 2, optimizer = "lbfgs")
stopifnot(isTRUE(all.equal(ctp[["Class abundances"]]$Pro, Sp$Dvchla)))

# 2.3.1.9014: the new solver is simulated_annealing(); the original is simulated_annealing_old()
a1 <- simulated_annealing(Sm, anneal = FALSE, verbose = FALSE)
a2 <- simulated_annealing_new(Sm, anneal = FALSE, verbose = FALSE)
a3 <- simulated_annealing(Sm, anneal = FALSE, verbose = FALSE, step = 0.01, check_converge = 50)
stopifnot(isTRUE(all.equal(a1[["Class abundances"]], a2[["Class abundances"]])),
          isTRUE(all.equal(a1[["Class abundances"]], a3[["Class abundances"]])))
o1 <- suppressMessages(simulated_annealing_old(Sm, Fm, niter = 2, verbose = FALSE, seed = 1))
stopifnot(abs(rowSums(o1[["Class abundances"]]) - Sm$Tchla) < 1e-8)

# 2.3.1.9015: one-standard-deviation reporting and the original-style convergence plot
sd1 <- simulated_annealing(Sm, verbose = FALSE, uncertainty = TRUE, ndraws = 200, niter = 10)
stopifnot(sd1$uncertainty$level == 0.6827,
          identical(dim(sd1[["Class abundances sd"]]), dim(sd1[["Class abundances"]])),
          !is.null(sd1[["F interval"]]$sd),
          all(c("iter", "phyto", "pigment", "ratio") %in% names(sd1$F_mat_iter)),
          max(sd1$F_mat_iter$iter) == 10, inherits(sd1$converge_plot, "ggplot"),
          inherits(sd1$prior_plot, "ggplot"))

# 3.0.0.9001: curvature, precision diagnostics, class groups, correlation,
# ratio-only intervals, fixed-ratio uncertainty, analytic interval level.
for (cv in c("gauss_newton", "hessian")) {
  pc <- fit_pigments_prior(Sp2, Fp2, bp, niter = 10, uncertainty = TRUE, ndraws = 200,
                           curvature = cv, class_groups = list(AB = c("A", "B")))
  stopifnot(nrow(pc$precision) == 1L, pc$precision$curvature == cv,
            pc$precision$condition >= 1, pc$precision$weakest_data_share >= 0,
            pc$uncertainty$curvature == cv,
            isSymmetric(unname(pc$uncertainty$correlation)),
            all(abs(diag(pc$uncertainty$correlation) - 1) < 1e-12),
            identical(dim(pc$uncertainty$groups$sd), c(nrow(Sp2), 1L)),
            identical(dim(pc$uncertainty$ratio_only$sd), dim(pc$uncertainty$sd)),
            median(pc$uncertainty$ratio_only$sd) <= median(pc$uncertainty$sd) + 1e-12,
            all(pc$uncertainty$groups$sd <= rowSums(pc$uncertainty$sd) + 1e-12))
}
stopifnot(pc$precision$min_data_eigenvalue > -1e6)
gnp <- fit_pigments_prior(Sp2, Fp2, bp, niter = 10, curvature = "gauss_newton")
stopifnot(gnp$precision$min_data_eigenvalue > -1e-6 * gnp$precision$condition, gnp$precision$clipped == 0L)
# The quick ratio interval (no draws) follows level.
i68 <- fit_pigments_prior(Sp2, Fp2, bp, anneal = FALSE)
i95 <- fit_pigments_prior(Sp2, Fp2, bp, anneal = FALSE, level = 0.95)
w68 <- log(i68[["F interval"]]$upper["A", "p"] / i68[["F interval"]]$lower["A", "p"])
w95 <- log(i95[["F interval"]]$upper["A", "p"] / i95[["F interval"]]$lower["A", "p"])
stopifnot(abs(w95 / w68 - qnorm(0.975) / qnorm(0.84135)) < 0.02)
# Every ratio fixed: abundances still get intervals from the residual noise.
bfix <- data.frame(k = c("A","A","B","B","A","B"), p = c("p","r","q","r","Tchla","Tchla"),
                   l = c(.35,.2,.8,.1,1,1), u = c(.35,.2,.8,.1,1,1))
fx <- fit_pigments_prior(Sp2, Fp2, bfix, uncertainty = TRUE, ndraws = 100)
stopifnot(fx$uncertainty$method == "fixed ratios", all(fx$uncertainty$sd >= 0),
          median(fx$uncertainty$sd) > 0, all(is.finite(fx$uncertainty$lower)))
# Stable sd for nearly constant rows.
rs <- phytoclass:::row_summary(matrix(1e6 + c(0, 1e-3, 2e-3, 3e-3), 1), c(.5))
stopifnot(abs(rs$sd - sd(c(0, 1e-3, 2e-3, 3e-3))) < 1e-8)

# trade_limits(): the transfer it reports leaves every fitted pigment unchanged
# and every ratio within its bounds.
tl_res <- suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 20,
                                               class_groups = list(DH = c("Diatoms-2", "Haptophytes"))))
tl <- trade_limits(tl_res)
stopifnot(nrow(tl$pairs) > 0, all(tl$pairs$min_shift <= 0), all(tl$pairs$max_shift >= 0),
          all(tl$pairs$max_shift <= 1), identical(tl$pairs, tl_res$identifiability),
          all(abs(tl_res[["Group abundances"]]$DH - rowSums(tl_res[["Class abundances"]][, c("Diatoms-2", "Haptophytes")])) < 1e-12))
top <- tl$pairs[1, ]
stopifnot(top$min_shift < 0, top$donor_low < top$donor_now, top$donor_high > top$donor_now)
Ffit <- tl_res[["F matrix"]]
Cfit <- as.matrix(tl_res[["Class abundances"]])[, rownames(Ffit)]
bb <- tl_res$bounds
idx <- cbind(match(bb$class, rownames(Ffit)), match(bb$pigment, colnames(Ffit)))
shifted <- function(a) {
  C2 <- Cfit; F2 <- Ffit
  C2[, top$receiver] <- Cfit[, top$receiver] + a * Cfit[, top$donor]
  C2[, top$donor] <- (1 - a) * Cfit[, top$donor]
  F2[top$donor, ] <- (Ffit[top$donor, ] - a * Ffit[top$receiver, ]) / (1 - a)
  list(C = C2, F = F2)
}
# Both ends of the range fit identically, keep abundances non-negative and
# ratios within their bounds.
for (a in c(top$min_shift, top$max_shift) * (1 - 1e-9)) {
  sh <- shifted(a)
  stopifnot(max(abs(sh$C %*% sh$F - Cfit %*% Ffit)) < 1e-9 * max(Cfit %*% Ffit),
            all(sh$F[idx] >= bb$min_used * (1 - 1e-6)), all(sh$F[idx] <= bb$max_used * (1 + 1e-6)),
            all(sh$F >= -1e-12), all(sh$C >= -1e-9))
}
# The feasible range does not depend on where the fit lies within it: from
# the low end, the same span is found and the warning remains.
sh <- shifted(top$max_shift * (1 - 1e-9))
moved <- tl_res
moved[["F matrix"]] <- sh$F
moved[["Class abundances"]] <- as.data.frame(sh$C)
tl2 <- trade_limits(moved)
row2 <- tl2$pairs[tl2$pairs$receiver == top$receiver & tl2$pairs$donor == top$donor, ]
stopifnot(abs(row2$median_points - top$median_points) < 1e-4 * top$median_points,
          abs(row2$donor_low - top$donor_low) < 1e-3, abs(row2$donor_high - top$donor_high) < 1e-3)
w2 <- tryCatch(phytoclass:::identifiability_warning(tl2$pairs, 10), warning = function(w) conditionMessage(w))
stopifnot(is.character(w2), grepl("cannot be separated", w2))
# Clusters: per-cluster ranges and the worst cluster.
tlc <- suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 10,
                                            clusters = rep(1:2, length.out = nrow(Sp))))
tc <- trade_limits(tlc)
stopifnot(is.list(tc$range), length(tc$range) == 2L, all(c("worst_cluster", "worst_cluster_points") %in% names(tc$pairs)),
          all(tc$pairs$worst_cluster_points >= 0), nrow(tc$by_cluster) == 2L * nrow(tc$pairs))
# Repeated group members are counted once; correlation can be skipped.
dup <- withCallingHandlers(simulated_annealing(Sp, verbose = FALSE, niter = 5, uncertainty = TRUE, ndraws = 50,
                                               correlation = FALSE, identifiability_threshold = Inf,
                                               class_groups = list(D = c("Diatoms-2", "Diatoms-2"))),
                           warning = function(w) if (grepl("repeated", conditionMessage(w))) invokeRestart("muffleWarning"))
stopifnot(max(abs(dup[["Group abundances"]]$D - dup[["Class abundances"]][["Diatoms-2"]])) < 1e-12,
          is.null(dup$uncertainty$correlation))
# Per-ratio prior widths from an sd_log column.
mm <- as.data.frame(min_max)
mm$sd_log <- NA_real_
mm$sd_log[mm[[1]] == "Haptophytes" & mm[[2]] == "X19hex"] <- 0.2
ps <- suppressWarnings(simulated_annealing(Sp, user_defined_min_max = mm, verbose = FALSE, anneal = FALSE))
stopifnot(abs(ps$prior$sd_log["Haptophytes", "X19hex"] - 0.2) < 1e-12,
          ps$prior$sd_log["Haptophytes", "Fuco"] > 0.2)
# Warning for classes that cannot be separated, and none when switched off.
w <- tryCatch(simulated_annealing(Sp, verbose = FALSE, niter = 5, test_absent = "off"), warning = function(w) conditionMessage(w))
stopifnot(is.character(w), grepl("cannot be separated", w))
quiet <- withCallingHandlers(simulated_annealing(Sp, verbose = FALSE, niter = 5,
                                                identifiability_threshold = Inf),
                             warning = function(w) if (grepl("cannot be separated", conditionMessage(w)))
                               stop("unexpected identifiability warning"))
# Matrix_checks names the pigments it removes, not the ones it keeps.
msgs <- character(0)
withCallingHandlers(Matrix_checks(Sm, Fm), message = function(m) {
  msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
rare <- msgs[grepl("less than 1%", msgs)]
stopifnot(length(rare) <= 1L, !any(grepl("Tchla", rare)))

# 3.0.0.9003: the minimum of a class's only marker pigment is not lowered by
# default (it would let the class absorb Tchla); widen_sole_markers = TRUE
# restores it.
set.seed(21)
Fq <- rbind(A = c(p = .4, q = 0, r = .3, Tchla = 1), B = c(0, .05, 0, 1))
bq <- data.frame(k = c("A","A","B","A","B"), p = c("p","r","q","Tchla","Tchla"), l = c(.1,.1,.2,1,1), u = c(1,1,1,1,1))
Sq <- as.data.frame(matrix(rgamma(80, 1), 40) %*% Fq * exp(matrix(rnorm(160, 0, .03), 40)))
fq0 <- fit_pigments_prior(Sq, (Fq > 0) * 1, bq, niter = 10)
fq1 <- fit_pigments_prior(Sq, (Fq > 0) * 1, bq, niter = 10, widen_sole_markers = TRUE)
b0 <- fq0$bounds[fq0$bounds$class == "B", ]; b1 <- fq1$bounds[fq1$bounds$class == "B", ]
stopifnot(b0$min_used == b0$min, b0$widened == 0L, b0$at_bound, b1$min_used < b1$min, b1$widened > 0L)

# 3.0.0.9008: small classes the data do not support are flagged by default
# ("warn"), removed with "remove" (zero abundance, NA uncertainty), and not
# tested with "off"; TRUE/FALSE read as "remove"/"off".
warned <- NULL
ab_w <- suppressMessages(withCallingHandlers(simulated_annealing(Sp, verbose = FALSE, niter = 10, identifiability_threshold = Inf),
  warning = function(w) { if (grepl("do not support", conditionMessage(w))) warned <<- conditionMessage(w); invokeRestart("muffleWarning") }))
tw <- ab_w$absent_test
stopifnot(!is.null(warned), grepl("complexity penalty", warned), tw$favours_removal[tw$class == "Syn"], !any(tw$removed),
          "Syn" %in% rownames(ab_w[["F matrix"]]),
          isTRUE(all.equal(tw$delta_log_evidence, tw$delta_fit + tw$delta_penalty)),
          all(abs(tw$delta_penalty[!is.na(tw$delta_penalty)] - 0.5 * nrow(Sp) * log(ncol(ab_w[["F matrix"]]))) < 1e-8))
ab <- suppressMessages(suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 10, test_absent = "remove",
                                                            uncertainty = TRUE, ndraws = 50)))
rm_ab <- ab$absent_test$class[ab$absent_test$removed]
stopifnot("Syn" %in% rm_ab, !("Dinoflagellates-1" %in% rm_ab), all(ab[["Class abundances"]]$Syn == 0),
          all(is.na(ab[["Class abundances sd"]]$Syn)), all(is.na(ab[["Class abundances upper"]]$Syn)),
          !("Syn" %in% rownames(ab[["F matrix"]])), all(abs(rowSums(ab[["Class abundances"]]) - Sp$Tchla) < 1e-8))
ab_true <- suppressMessages(suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 5, test_absent = TRUE)))
stopifnot(any(ab_true$absent_test$removed))
ab0 <- suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 10, test_absent = "off"))
ab0f <- suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 5, test_absent = FALSE))
stopifnot(is.null(ab0$absent_test), is.null(ab0f$absent_test), "Syn" %in% rownames(ab0[["F matrix"]]),
          identical(names(ab0[["Class abundances"]]), names(ab[["Class abundances"]])))
msg <- tryCatch(suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 5, test_absent = "remove")),
                message = function(m) conditionMessage(m))
stopifnot(is.character(msg), grepl("uncertainty NA", msg))

# Regression: no class under the threshold (crashed in 3.0.0.9007).
set.seed(4)
Fr <- as.matrix(Fm); Fr[Fr > 0] <- 1
limr <- phytoclass:::Default_min_max(as.data.frame(min_max), Fr)
Ftr <- Fr; Ftr[Fr > 0] <- sqrt(limr[[1]] * limr[[2]])
Sr <- as.data.frame(matrix(runif(30 * 8, 0.5, 1), 30) %*% Ftr); colnames(Sr) <- colnames(Fr)
rr <- suppressWarnings(simulated_annealing(Sr, Fr, do_matrix_checks = FALSE, verbose = FALSE, niter = 5, test_absent = "remove"))
stopifnot(is.data.frame(rr$absent_test), nrow(rr$absent_test) == 0L)
# Regression: every ratio fixed (crashed in 3.0.0.9007).
mmf <- data.frame(Class = rownames(Fr)[which(Fr > 0, arr.ind = TRUE)[, 1]], Pig_Abbrev = colnames(Fr)[which(Fr > 0, arr.ind = TRUE)[, 2]])
mmf$min <- mmf$max <- Ftr[cbind(match(mmf$Class, rownames(Fr)), match(mmf$Pig_Abbrev, colnames(Fr)))]
Cf <- matrix(runif(30 * 8, 0.5, 1), 30); Cf[, 8] <- 0.001
Sf <- as.data.frame(Cf %*% Ftr); colnames(Sf) <- colnames(Fr)
rf <- suppressMessages(suppressWarnings(simulated_annealing(Sf, Fr, do_matrix_checks = FALSE, verbose = FALSE,
                                                            user_defined_min_max = mmf, test_absent = "remove")))
stopifnot(is.data.frame(rf$absent_test), all(is.finite(rf$absent_test$delta_log_evidence[rf$absent_test$note == "tested"])))
# Fixed ratio matrices have finite evidence in compare_models() (3.0.0.9009).
cmf <- suppressWarnings(compare_models(Sf, list(all = rownames(Fr), no_Syn = rownames(Fr)[-8]), Fmat = Fr,
                                       user_defined_min_max = mmf, do_matrix_checks = FALSE))
stopifnot(all(is.finite(cmf$log_evidence)), abs(sum(cmf$probability) - 1) < 1e-12)
# Regression: a rare own marker is kept by Matrix_checks() (1 of 116 samples).
big <- Sm[rep(1:29, 4), ]; big$Per <- 0; big$Per[7] <- 0.01
rb <- suppressMessages(suppressWarnings(simulated_annealing(big, verbose = FALSE, niter = 5)))
stopifnot("Dinoflagellates-1" %in% rownames(rb[["F matrix"]]), "Per" %in% colnames(rb[["F matrix"]]))
stopifnot(!("Per" %in% colnames(Matrix_checks(big, Fm)$Snew)), "Per" %in% colnames(Matrix_checks(big, Fm, keep_pigments = "Per")$Snew))

# A class whose own marker pigment is detected is never removed; a detection
# limit above the measured values lets it be tested again.
rare_w <- NULL
sm_t <- suppressMessages(withCallingHandlers(simulated_annealing(Sm, verbose = FALSE, niter = 10),
  warning = function(w) { if (grepl("detected in only", conditionMessage(w))) rare_w <<- conditionMessage(w)
                          invokeRestart("muffleWarning") }))$absent_test
stopifnot(!sm_t$favours_removal[sm_t$class == "Dinoflagellates-1"], grepl("Per detected in 1 of 29 samples \\(rare\\)", sm_t$note[sm_t$class == "Dinoflagellates-1"]),
          !is.null(rare_w), grepl("kept for the whole dataset", rare_w))
sm_r <- suppressMessages(suppressWarnings(simulated_annealing(Sm, verbose = FALSE, niter = 10, rare_marker = "test", test_absent = "remove")))$absent_test
stopifnot(sm_r$removed[sm_r$class == "Dinoflagellates-1"], grepl("^tested", sm_r$note[sm_r$class == "Dinoflagellates-1"]))
sp_t <- ab$absent_test
stopifnot(!sp_t$removed[sp_t$class == "Cryptophytes"], grepl("Allo detected", sp_t$note[sp_t$class == "Cryptophytes"]))
sm_dl <- suppressMessages(suppressWarnings(simulated_annealing(Sm, verbose = FALSE, niter = 10, test_absent = "remove",
                                                               detection_limit = c(Per = 0.05))))$absent_test
stopifnot(sm_dl$note[sm_dl$class == "Dinoflagellates-1"] == "tested", sm_dl$removed[sm_dl$class == "Dinoflagellates-1"])
sp_rw <- FALSE
invisible(suppressMessages(withCallingHandlers(simulated_annealing(Sp, verbose = FALSE, niter = 5, identifiability_threshold = Inf),
  warning = function(w) { if (grepl("detected in only", conditionMessage(w))) sp_rw <<- TRUE; invokeRestart("muffleWarning") })))
stopifnot(!sp_rw)


# 3.0.0.9009: prior_sd given as a matrix or as an sd_log column gives the same
# screening, weights and fit.
mmp <- as.data.frame(min_max); mmp$sd_log <- NA; mmp$sd_log[mmp[[1]] == "Syn" & mmp[[2]] == "Zea"] <- 0.1
Fp0 <- suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 5, test_absent = "off"))[["F matrix"]]
psd <- matrix(NA, nrow(Fp0), ncol(Fp0), dimnames = dimnames(Fp0)); psd["Syn", "Zea"] <- 0.1
for (wt in c("bounded", "estimate")) {
  pa <- suppressMessages(suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 5, prior_sd = psd, weighting = wt)))
  pb <- suppressMessages(suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 5, user_defined_min_max = mmp, weighting = wt)))
  stopifnot(isTRUE(all.equal(pa$absent_test, pb$absent_test)), isTRUE(all.equal(pa$weights, pb$weights)),
            max(abs(as.matrix(pa[["Class abundances"]]) - as.matrix(pb[["Class abundances"]]))) < 1e-10)
}
# pigment_sd: known measurement uncertainty widens the noisier samples.
set.seed(9)
Fq2 <- rbind(A = c(p = .4, q = 0, r = .3, Tchla = 1), B = c(0, .5, .2, 1))
bq2 <- data.frame(k = c("A","A","B","B","A","B"), p = c("p","r","q","r","Tchla","Tchla"), l = c(.1,.1,.1,.05,1,1), u = c(1,1,1,1,1,1))
Cq2 <- matrix(rgamma(80, 2), 40); rel <- rep(c(0.02, 0.2), 20)
Xq2 <- Cq2 %*% Fq2; Sq2 <- as.data.frame(pmax(Xq2 * (1 + matrix(rnorm(160), 40) * rel), 0))
sdq <- as.matrix(Sq2) * rel
pq <- suppressMessages(suppressWarnings(simulated_annealing(Sq2, (Fq2 > 0) * 1, user_defined_min_max = bq2, do_matrix_checks = FALSE,
                                                          verbose = FALSE, niter = 5, uncertainty = TRUE, ndraws = 200,
                                                          pigment_sd = sdq, test_absent = "off")))
nz <- pq$uncertainty$noise
rs <- as.matrix(pq[["Class abundances sd"]]) / rowSums(pq[["Class abundances"]])
stopifnot(nrow(nz) == 1L, nz$measurement_share > 0, nz$model_error_var >= 0,
          median(rs[rel == 0.2, ]) > median(rs[rel == 0.02, ]))
p1 <- suppressMessages(suppressWarnings(simulated_annealing(Sm, verbose = FALSE, niter = 5, uncertainty = TRUE, ndraws = 50, pigment_sd = 0.05)))
p2 <- suppressMessages(suppressWarnings(simulated_annealing(Sm, verbose = FALSE, niter = 5, uncertainty = TRUE, ndraws = 50, pigment_sd = c(Fuco = 0.1))))
stopifnot(p1$uncertainty$noise$measurement_share > 0, p2$uncertainty$noise$measurement_var < p1$uncertainty$noise$measurement_var * 50)
stopifnot(inherits(try(simulated_annealing(Sm, verbose = FALSE, niter = 5, uncertainty = TRUE, pigment_sd = matrix(0.1, 2, 2)), silent = TRUE), "try-error"))
# DV chl a and Tchla uncertainty reach Prochlorococcus through the same draw.
pro_sd <- function(ps) {
  r <- suppressMessages(suppressWarnings(simulated_annealing(Sp, verbose = FALSE, niter = 5, uncertainty = TRUE,
                                                             ndraws = 200, pigment_sd = ps, seed = 1)))
  pro <- grep("^Pro", colnames(r[["Class abundances"]]), value = TRUE)
  median(r[["Class abundances sd"]][, pro] / r[["Class abundances"]][, pro], na.rm = TRUE)
}
stopifnot(abs(pro_sd(c(Dvchla = 0.2)) - 0.2) < 0.04, pro_sd(c(Tchla = 0.2)) < 1e-8,
          abs(pro_sd(c(Dvchla = 0.2, Tchla = 0.05)) - 0.2) < 0.04)
# cluster_markers(): one cluster without usable markers; two regimes found when
# haptophyte marker ratios shift (data from validation/clustering/fav.R).
z0 <- suppressMessages(cluster_markers(Sm))
stopifnot(z0$k == 1L, all(z0$labels == 1L))
tr <- file.path(if (dir.exists("tests")) "tests" else ".", "data", "two_regimes.csv")
if (file.exists(tr)) {
  S2 <- read.csv(tr); F2 <- as.matrix(Fm); F2[F2 > 0] <- 1
  z2 <- suppressMessages(cluster_markers(S2, F2, kmax = 2, do_matrix_checks = FALSE))
  stopifnot(z2$k == 2L, min(table(z2$labels)) >= 25, z2$test$gain[2] > 2 * z2$test$gain_se[2])
}
# cluster_markers() with a single marker ratio (one feature) runs.
S1 <- Sp[rep(1:20, 3), intersect(colnames(Sp), colnames(Fm))]
z1 <- suppressMessages(cluster_markers(S1, kmax = 2, min_n = 20, folds = 3))
stopifnot(ncol(z1$features) == 1L, z1$k %in% 1:2)
