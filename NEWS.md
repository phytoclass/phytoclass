# phytoclass 3.0.0.9014 (development)

* Fixed (Python): `simulated_annealing()` failed when every ratio was fixed
  (all min = max in `user_defined_min_max`), as the fit returned no `bounds`
  table. It now returns an empty one. R was not affected.

# phytoclass 3.0.0.9013 (development)

* GPU solver (Python, and R's `method = "gpu"`): the exact NNLS now solves every
  support of the classes at once in a few large batched kernels, instead of
  looping over the 2^k - 1 supports with a device sync for each. Problems with
  fewer than 20,000 samples (such as the subsamples the prior is tuned on) run on
  the CPU even with `method = "gpu"`, where the GPU only added latency. Results
  are unchanged (largest difference from SciPy NNLS 1e-12). The CPU path keeps
  the loop over supports, which is faster in NumPy.

# phytoclass 3.0.0.9012 (development)

* `inst/SOLVERS.md` and `validation/clustering`: tests of which samples should
  share a ratio matrix. `Cluster()` is unchanged. On pooled datasets whose
  ratio matrices differ several-fold, it lowered the mean error from 5.7 to 5.1
  points of Tchla (3.3 if the sub-datasets are known), most when communities
  also differ between them; when ratios are the same everywhere it still splits
  and costs 0.1 to 0.3 points. Clustering on marker-pigment ratios, or moving
  samples to the ratio matrix that fits them best, did not help enough to add.

# phytoclass 3.0.0.9010 (development)

* Fixed: with `pigment_sd`, the uncertainty of DV chl a did not reach
  Prochlorococcus, and Tchla uncertainty did. The class carrying DV chl a was
  reset to the measured DV chl a in every draw and then scaled, with every other
  class, by an independently perturbed Tchla. Each draw now perturbs every
  measurement once and uses the same errors in the refit and when scaling to
  Tchla and DV chl a. On `Sp` (300 draws), the median relative sd of
  Prochlorococcus is 20% with 20% DV chl a uncertainty (was 0%), 0% with 20%
  Tchla uncertainty alone (was 20%), and 20% with 20% DV chl a and 5% Tchla
  (was 5%). The same fix is in Python.

# phytoclass 3.0.0.9009 (development)

* `pigment_sd` (new) propagates known measurement uncertainty of the pigments
  into the uncertainty draws: one number or a named vector (relative), or a
  matrix shaped like `S` (absolute, e.g. including detection limits). Each draw
  perturbs every measurement by its own uncertainty, adds the misfit beyond it
  (model error, estimated from the residuals), and scales the abundances by a
  perturbed Tchla. `uncertainty$noise` reports the residual, measurement and
  model-error variances. In simulations with half the samples at 3% noise and
  half at 20%, coverage of groups over 5% of Tchla rose from 47% to 69% in the
  noisy samples (nominal 68%) but fell from 58% to 52% in the clean ones, whose
  error comes mostly from the shared ratios. On `Sm`, 5% measurement noise
  explains 9% of the residual variance; the rest is model error.
* Fixed: an explicit `prior_sd` matrix was not passed to the absent-group
  screening or to weight estimation (`weighting = "estimate"`), so it could
  give different screening results from the same widths in an `sd_log`
  column. `compare_models()` gains `prior_sd`.
* Fixed: `compare_models()` returned NA evidence for a model with every ratio
  fixed; its log evidence is now minus the scaled misfit (nothing to integrate
  over), so such models are compared and screened like the others.
* `trade_limits()` documentation: the draw correlation is a mean over samples.

# phytoclass 3.0.0.9008 (development)

* `test_absent` is now `"warn"` (default), `"remove"` or `"off"` (TRUE and FALSE
  are read as `"remove"` and `"off"`). With `"warn"`, small groups the evidence
  does not support are kept and flagged: they may be absent or below what the
  inversion can resolve. A model-selection step should not silently decide
  that a real population is absent; in `Sp`-based simulations, Syn at 1% of
  Tchla was removed in 2 of 8 datasets.
* `absent_test` splits each test into the change in fit (`delta_fit`) and the
  complexity penalty saved (`delta_penalty`, n/2 log p per group). On `Sp`,
  Syn's +22.0 is a fit change of -4.4 plus a penalty of +26.4: the decision is
  driven by the penalty. `favours_removal` marks flagged groups; `removed` is
  TRUE only with `"remove"`.
* With `"remove"`, removed groups have abundance 0 and lower, upper and sd NA
  (previously 0), as their uncertainty is not known.
* Fixed: screening crashed when no group was under the threshold, and when
  every ratio was fixed (no evidence; such groups are now reported as not
  tested).
* Fixed: `Matrix_checks()` removed a pigment found in 1% of samples or fewer
  before the marker rule could keep its group (e.g. peridinin in 1 of 116
  samples). Marker pigments of a single group detected in any sample are now
  kept (`Matrix_checks(keep_pigments = )`).
* Validation scripts updated for the new modes; new figure of the evidence split.

# phytoclass 3.0.0.9007 (development)

* A small group kept only because its own marker is detected in fewer than 10%
  of samples (`rare_marker_fraction`) now triggers a warning, e.g. on `Sm`:
  peridinin detected in 1 of 29 samples, so dinoflagellates are kept for the
  whole dataset. `rare_marker = "test"` lets the evidence test decide for such
  groups instead (on `Sm` it removes the dinoflagellates), with a warning
  either way. `absent_test$note` marks these as "(rare)".
* `uncertainty` remains off by default (`uncertainty = FALSE`).

* `simulated_annealing()` now tests whether small groups are present at all
  (`test_absent = TRUE`, the default). Groups averaging under 2% of Tchla in a
  quick fit (`absent_threshold`) are tested one at a time, smallest first, with
  the marginal-likelihood evidence of `compare_models()`. A group is removed
  when the model without it has at least 10 more log evidence
  (`absent_evidence`). Removed groups are columns of zeros in the abundances,
  are named in a message, and the tests are returned as `absent_test`.
  `test_absent = FALSE` keeps every group. Python: the same arguments.
* A group is never removed when a marker pigment of its own (no other group in
  the ratio matrix has it: peridinin, alloxanthin, prasinoxanthin, 19'-hex) is
  above `detection_limit` in at least one sample (default 0, as values below
  detection are normally reported as 0; one number or a named vector by
  pigment). `absent_test$note` says why each small group was kept or tested.
* On `Sm`, dinoflagellates (peridinin in 1 of 29 samples) are kept and nothing
  is removed. On `Sp`, cryptophytes (alloxanthin) and dinoflagellates
  (peridinin) are kept and Syn (0.5% of Tchla; zeaxanthin is shared) is
  removed.
* The evidence test alone (without the marker rule), in `Sp`-based
  simulations: absent dinoflagellates were removed in 8 of 8
  datasets and dinoflagellates at 1% of Tchla in 0 of 8. Absent Syn was
  removed in 5 of 8 and Syn at 1% in 2 of 8; Zea is shared with other groups,
  so Syn below about 1% cannot be resolved. The mean error over all groups
  changed by less than 0.1 points of Tchla.
* `trade_limits()` matches abundance columns to the ratio matrix by name.

# phytoclass 3.0.0.9004 (development)

* No change to the fitting code. Validation scripts, figures and results added
  in `validation/` (excluded from the R build): accuracy and calibration on
  simulated data with relative and detection-limit noise, the `Sp`
  identifiability test, real-data figures, and an R against Python comparison.
* `inst/SOLVERS.md`: the remaining bias for nearly absent groups traced to the
  weight cap on trace pigments. Raising the cap helps only without
  detection-limit noise, so the defaults are kept.

# phytoclass 3.0.0.9003 (development)

* Bound widening no longer lowers the minimum of a class's only marker pigment
  (`widen_sole_markers = FALSE`, new default; e.g. Syn:Zea, Cryptophytes:Allo,
  Diatoms-2:Fuco). A very small sole-marker ratio lets the class act as almost
  pure chlorophyll a and absorb noise in Tchla. In 12 simulations based on
  `Sp` (5% noise) this raised the error in class fractions from 1.7 to 4.0
  points; with the protection it is 1.7, the same as without widening. With a
  quarter of the true ratios outside their bounds, protection keeps nearly all
  of the benefit of widening (3.3 points, against 3.1 unprotected and 6.6
  without widening). Results for `Sm` and `Sp` are unchanged (no bound is
  widened in either).

# phytoclass 3.0.0.9002 (development)

* `trade_limits()` now finds the full feasible range of each transfer, in both
  directions from the fitted solution (receiver to donor as well as donor to
  receiver, limited by non-negative abundances and the ratio bounds). The
  range, and so the warning, no longer depends on where in the range the fit
  landed. On `Sp`, the haptophytes could be anywhere from 15% to 58% of Tchla
  (median) with an identical fit; the fit gives 44%. New columns: `min_shift`,
  `max_shift`, and the donor's and receiver's contributions at both ends
  (`donor_low`, `donor_now`, `donor_high`, `receiver_low`, ...).
* With clusters, the identifiability warning is judged on the worst cluster
  (`worst_cluster`, `worst_cluster_points`; per-cluster ranges in
  `trade_limits()$by_cluster`), so a problem in one cluster is not hidden by
  the overall median.
* The projected Gauss-Newton curvature uses an SVD basis of the active
  profiles instead of solving the normal equations, which is stable when
  profiles are nearly dependent.
* `uncertainty$correlation` is now the mean over samples (accumulated block by
  block, so memory no longer grows with the number of samples) and can be
  skipped with `correlation = FALSE`.
* `prior_sd`, or an `sd_log` column in the bounds table, sets prior standard
  deviations (log scale) for individual ratios. Ratios without a value keep
  the default width; the default bounds table has no such column, so results
  are unchanged.
* Repeated classes in `class_groups` are counted once, with a warning.

# phytoclass 3.0.0.9001 (development)

## Uncertainty and identifiability
* `trade_limits()`: for every pair of classes, the largest share of one that
  can be reassigned to the other while every fitted pigment stays exactly the
  same and every ratio stays within its bounds. `simulated_annealing()` returns
  the table as `identifiability` and warns when a pair can trade a median of at
  least `identifiability_threshold` (default 10) percent of Tchla. On `Sp`, up
  to 67% of the haptophytes can be moved into diatoms with an identical fit.
* `class_groups` (e.g. `list(Combined = c("Diatoms-2", "Haptophytes"))`) returns
  `Group abundances` and, with `uncertainty = TRUE`, their lower, upper and sd
  computed within each draw. On `Sp` the combined diatom and haptophyte
  interval is 4.7% of Tchla, against about 53% for each group alone.
* `uncertainty$correlation`: median correlation between class abundances
  across draws. `uncertainty$ratio_only`: intervals without the abundance
  noise, from the same draws.
* `precision`: per cluster, the smallest eigenvalue of the data curvature,
  how many eigenvalues were clipped, the condition number, and the weakest
  posterior direction (its sd, the share of its precision that comes from the
  data, and the ratios that load on it).
* `curvature = "gauss_newton"` (new default) uses the projected Gauss-Newton
  approximation, positive semi-definite by construction; `"hessian"` keeps the
  finite-difference Hessian, now recomputed by central differences at the
  final ratios instead of being reused from a nearby annealing step. Either
  way negative eigenvalues of the data curvature (a ratio pressed on its bound,
  or a flat direction) are set to zero so that the prior alone sets the
  precision along them. In synthetic tests both gave the same accuracy and
  coverage as 3.0.0.9000; the marginal likelihood values change slightly.
* Uncertainty is available when every ratio is fixed (residual noise only).

## Bug fixes
* The quick ratio interval returned without draws used 1.96 whatever `level`
  was; it now follows `level`.
* Interval standard deviations are computed in two passes (no cancellation for
  nearly constant draws) and with the n - 1 denominator.
* `Matrix_checks()` listed the pigments it kept under "Removing pigments that
  occur in less than 1% of samples"; it now lists those removed, and prints
  nothing when none are.

# phytoclass 3.0.0.9000 (development)
* Uncertainty is reported as one standard deviation by default
  (`level = 0.6827`); `Class abundances sd` and the sd of each ratio
  (`F interval$sd`) are returned. Use `level = 0.95` for 95% intervals.
* `simulated_annealing()` returns `F_mat_iter` and `converge_plot`, the pigment
  ratios through the annealing, as `simulated_annealing_old()` does; the
  marginal-likelihood trace is now `prior_plot`.

## Major changes (new solver)
* `simulated_annealing()` now uses a new solver: the pigment ratios are found
  by a deterministic gradient search, with class abundances solved by
  non-negative least squares for each candidate ratio matrix (variable
  projection), and simulated annealing tunes a Gaussian prior on the log
  ratios, scored by marginal likelihood. Inputs and outputs are unchanged,
  plus `Weighted RMSE`, `F interval`, `prior`, `score`, `bounds` and, with
  `uncertainty = TRUE`, `Class abundances lower` and `upper`.
* The original algorithm is available as `simulated_annealing_old()`.
  `simulated_annealing_new()`, the name used in earlier development versions,
  remains as an alias of `simulated_annealing()`.

## New features
* Ratio bounds that the fit presses against are widened when this raises the
  marginal likelihood (`widen_bounds`, `max_widen`, `widen_factor`,
  `widen_threshold`).
* Posterior intervals for ratios and class abundances (`uncertainty = TRUE`).
* `chemtax()`: a CHEMTAX-style method (steepest descent from seed ratios, ratio
  limits, randomised starts) on the same data preparation, for comparison.
* `fit_pigments()` and `fit_pigments_prior()` expose the solvers directly;
  `method = "gpu"` runs a batched exact solver through CuPy.
* `compare_models()` compares class sets by approximate marginal likelihood.
* Clusters with more than `anneal_subsample` samples have the prior annealed on
  a subsample, which keeps large datasets fast.
* An equivalent Python package with the same functions.

See `inst/SOLVERS.md` for the methods and test results.

# phytoclass 3.0.0
## Functionality-breaking change
Previous version performed "major pigment" checks using a set of hard-coded
taxa-pigment pairs.
When a major pigment was not included in the sample set, the taxa was dropped.

For phytoclass>=3.0.0, these major pigments are indicated using '2's in the 
F matrix.

The default behavior, specified by the following matrix:

```R
check_mat <-
  matrix(
    c(
      c(
        "Chlorophytes", "Prasinophytes", "Prasinophytes", "Dinoflagellates-1",
        "Diatoms-1", "Diatoms-2", "Syn", "Cryptophytes", "Haptophytes-H",
        "Haptophytes-L", "Diatoms-1", "Pelagophytes", "Prasinophytes"
      ),
      c(
        "Chl_b", "Chl_b", "Pra", "Per", "Chl_c1", "Fuco", "Zea", "Allo",
        "X19hex", "X19hex", "Fuco", "X19but", "Chl_b"
      )
    ),
    ncol = 2
  )
```

Is reproduced using an updated default F matrix that includes '2's.

Some very rare edge cases will function differently.
Older custom F matrices using only '1's will no longer do the major pigment 
check for the exact string matches above.

# phytoclass 2.3.1
## Enhancements
* Updated `min_max.rda` using new pigment ratio min/max from Simon Wright.
* Improve "custom-example" vignette to use southern ocean `min_max`.

# phytoclass 2.3.0
This version update removes internal functions that became unused once combined
into a single function. The sets of functions include "Conduit", "Fac_F_RR",
"Minimise_elements" and "Random_neighbor".
## New features
* `convergence_figure()` was added in `simulated_annealing_Prochloro()`
* Progress bar was added in `simulated_annealing_Prochloro()`
* `Cluster()` now accepts a `row_ids` input vector to name each sample
* `Cluster()` exports an `assigments` item that relates the ID to the cluster
* `Cluster()` checks if data.frame input has a column of strings and removes 
  them prior to clustering

## Bug Fixes
* The figure functions would `error` if the number of colors needed exceeded 11.
  Now, the figure functions can handle additional colors.
* `Cluster()` had an issue if given a matrix without rownames and would error, 
  now will convert to data.frame prior to running boxcar normalising

# phytoclass 2.2.0
* Add automatic switch to Prochlorococcus function based on dvchl column
* added convergence plot

# phytoclass 2.1.0
* performance improvements
* improved documentation
* + continuous integration
* + tests
* improved matrix checks
* improved error messages

# phytoclass 2.0.0

# phytoclass 1.2.0

# phytoclass 1.1.0

# phytoclass 0.0.0.9000

* Added a `NEWS.md` file to track changes to the package.

# phytoclass 1.1.0

## Breaking changes

## New features

We have added a function which allows for chlorophyll derivations for prochlorococcus.

## Minor improvements and fixes

We have improved documentation, and relabelled groups, such as 'Diatom-1' instead of 'Diatom-A'.
