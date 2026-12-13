Note: from 3.0.0.9000 the new solver is `simulated_annealing()` (formerly
`simulated_annealing_new()`, kept as an alias), and the original algorithm is
`simulated_annealing_old()`. Names below follow the new convention.

# Experimental pigment solvers
Install this source archive with R and the package's usual CRAN dependencies.
For the CPU version, install the additional CRAN package `nnls`.
From the folder containing the downloaded archive:
```r
install.packages("phytoclass_2.3.1.9009.tar.gz", repos = NULL, type = "source")
library(phytoclass)
result <- fit_pigments(Sm)
result$starts
result[["Class abundances"]]
```
See `?fit_pigments` for weights, ratio bounds, DV chlorophyll accounting and convergence.
`fit_pigments()` and `fit_pigments_prior()` fit concentrations as supplied, with
the `Bounded_weights()` formula as default weights. `simulated_annealing()`
first normalises each sample to unit sum and weights pigments as
`simulated_annealing_old()` does, and returns the same output structure.
Legacy functions remain available. No Python environment is required for CPU fits.

## GPU solver for large data (`method = "gpu"`)
Uses the same profiled objective as the CPU solver. All samples share one Gram
matrix, so the per-sample NNLS is solved exactly on the GPU with one matrix
product per class support; L-BFGS-B over the free ratios runs on the CPU.
Install `reticulate`, then a Python environment with NumPy, SciPy and CuPy
matching your CUDA version (for example `pip install numpy scipy cupy-cuda12x`),
and select it with `reticulate::use_python()`.
```r
fit <- fit_pigments(S, Fmat, bounds, method = "gpu")
```
`options(phytoclass.gpu_dtype = "float32")` halves device memory and suits
consumer GPUs with slow double precision (class abundances differ from
double precision by about 0.1% of the largest value).
`options(phytoclass.gpu_device = "cpu")` runs the same code with NumPy.

For image-scale data, fit the ratios on a representative subsample, then apply
them to every pixel by fixing min = max at the fitted values. Reuse the
subsample's weights so every pixel is fitted with the same weighting:
```r
fit <- fit_pigments(S[sub, ], Fmat, bounds, method = "gpu")
Ff <- fit[["F matrix"]]
nz <- which(Ff > 0, arr.ind = TRUE)
fixed <- data.frame(class = rownames(Ff)[nz[, 1]], pigment = colnames(Ff)[nz[, 2]],
                    min = Ff[nz], max = Ff[nz])
all <- fit_pigments(S, Ff, fixed, weights = fit$weights, method = "gpu")
```
Set `PHYTOCLASS_TEST_GPU=true` before R CMD check to run its integration test.

## CHEMTAX-style comparison: `chemtax()` (2.3.1.9013)
`chemtax()` re-implements the CHEMTAX approach (Mackey et al. 1996) with the
randomised seeds of Wright et al. (2009) on the same data preparation and
weights as the other functions: steepest descent on the ratios with NNLS
abundances, each ratio limited to seed/5 to seed x 5 (`ratio_limit`), 60
starts randomised +-35% around the seed, and the best 6 ratio matrices
averaged. Supply literature seed ratios with `seed_ratios`; the default seed is
the geometric midpoint of each min/max range.

In synthetic tests (12 datasets of 30 samples, 5% noise, true ratios inside
min_max, the same weights for every method), the error in class fractions was:

| Method | Error | Ratios within 25% | Time |
| --- | --- | --- | --- |
| `simulated_annealing_old()` | 2.1% | 69% | 32 s |
| `simulated_annealing_old()`, ratios scored on the weighted error | 2.1% | 72% | 51 s |
| `chemtax()`, seed drawn independently of the truth | 5.7% | 36% | 17 s |
| `simulated_annealing()` | 1.5% | 82% | 11 s |

CHEMTAX's error rose with seed error: 1.9% for seeds typically within x1.3 of
the true ratios, 2.5% within x1.6, 3.8% within x2.7 and 4.6% for the min/max
midpoint. Its search was not the limit (more iterations or L-BFGS gave the same
result): the limits around a poor seed exclude some true ratios. On `Sm` and
`Sp`, seeds drawn within min_max gave diatom shares from 7% to 50% and 7% to
80%.

## Run time (2.3.1.9011)
Almost all of the run time is spent refitting the ratios (L-BFGS over exact
NNLS) each time annealing proposes a new prior. 2.3.1.9011 cuts it without
changing the method or its results:
- a faster NNLS optimality check (no `apply`, `ifelse` or `sweep`);
- after a bound is widened, the fit restarts from the previous solution and
  annealing continues from the previous prior for half as many iterations;
- with one cluster, prior uncertainty for the intervals comes from a weighted
  grid of 13 prior widths instead of 200 Metropolis steps;
- clusters with more than `anneal_subsample` samples (default 300) have the
  prior annealed on a random subsample, then all samples are refitted with the
  chosen prior and bounds.

On 30 synthetic samples with intervals the run time fell from 42 s to 15 s
(about 40 s for `simulated_annealing_old()`), with unchanged error (1.6% and 3.0%
in class fractions with true ratios inside and partly outside min_max) and
coverage. Without intervals, 1,000 samples take about 1 minute and 10,000
about 1.5 minutes; intervals add roughly 0.03 s per sample. A fixed prior
(`anneal = FALSE`) is 3 to 6 times faster still. With many samples the error
is limited by noise-model bias rather than by the search: the fitted ratios
reach a lower loss than the true ratios.

## RMSE versus weighted RMSE (2.3.1.9010)
`RMSE` is computed as in `simulated_annealing_old()`: unweighted, on the
row-normalised data, so it is dominated by Tchla (about half of every
normalised sample). `simulated_annealing_old()` searches the ratios to minimise
this RMSE, while the new methods minimise the weighted error, in which every
pigment counts, and report it as `Weighted RMSE`. The new methods can therefore
show a slightly higher `RMSE` while fitting the marker pigments far better. In
synthetic tests with the true ratios inside min_max, `simulated_annealing_old()`
gave the lower RMSE on 8 of 8 datasets (0.0057 vs 0.0062) but the higher
weighted RMSE on 8 of 8 (0.025 vs 0.015) and the larger error in class
fractions on 7 of 8 (2.3% vs 1.6%).

## Annealing, prior sampling and bound widening (2.3.1.9009 and later)
- Annealing is always on. With one cluster it searches only the overall prior
  width; with pooled clusters it also searches a centre for every ratio.
- With `uncertainty = TRUE`, a Metropolis chain at temperature 1 samples the
  prior settings after annealing (`hyper_draws`), and the interval draws are
  split across the sampled priors.
- Bounds that a fitted ratio presses on are widened by `widen_factor` (default
  2) for up to `max_widen` rounds (default 2), and a widening is kept only if
  the log marginal likelihood rises by at least `widen_threshold` (default 2).
  The prior keeps its original centre and width. `bounds` in the output lists
  the bounds used.

Synthetic tests (single clusters of 30 samples, 5% noise, 8 datasets each):

| True ratios | Setting | Class-fraction error | 95% coverage |
| --- | --- | --- | --- |
| inside bounds | fixed prior, no widening | 0.0153 | 91% |
| inside bounds | defaults | 0.0156 | 91% |
| a quarter up to 3x outside | fixed prior, no widening | 0.0648 | 67% |
| a quarter up to 3x outside | defaults | 0.0298 | 95% |

## Prior on pigment ratios (`fit_pigments_prior`)
Adds a Gaussian prior on the log ratios, which stops the fit chasing noise in
directions the data cannot resolve. Simulated annealing searches the prior,
scoring each candidate by its Laplace-approximated marginal likelihood; with
several clusters the prior (a centre shift for each ratio and an overall width)
is learned from all of them.
```r
fit <- fit_pigments_prior(S, Fmat, bounds, clusters = Cluster(S)$assignments$Clust)
fit$prior$centre      # learned prior centre
fit[["F interval"]]   # approximate 95% bounds on each ratio
```
Both `method = "varpro"` and `method = "gpu"` are supported. The GPU path keeps
each cluster's data on the device; it suits few large clusters, and the CPU is
faster for many small ones.

## Uncertainty (`uncertainty = TRUE`)
`simulated_annealing()` and `fit_pigments_prior()` return intervals for
every class abundance (`Class abundances lower`/`upper`, plus median, mean and
sd in `uncertainty`). Ratios are drawn from the Laplace approximation at the
best fit, truncated to the bounds; for each draw the abundances are refitted to
the fitted pigments plus residual noise (`abundance_noise = TRUE`). In synthetic
tests, nominal 95% intervals covered the true abundances 92% of the time
(`uncertainty_method = "laplace"`, default) and 83% with `"psis"` (importance
reweighting, diagnostic `k` should stay below 0.7).

## Classes the pigments cannot separate (3.0.0.9001, two-sided from 3.0.0.9002)
Some classes can trade abundance without any change in the fitted pigments.
If a donor class contains every pigment of a receiver class, moving a share
alpha of the donor's chlorophyll to the receiver, and rescaling the donor's
ratios to (F_d - alpha F_r) / (1 - alpha), leaves C F exactly unchanged.
Negative alpha moves part of the receiver to the donor instead. Only the ratio
bounds, non-negative abundances and the prior then decide how much each class
gets. `trade_limits()` gives the full feasible range of alpha for every
ordered pair, and `simulated_annealing()` warns when that range spans a median
of at least 10% of Tchla in any cluster (`identifiability_threshold`). As the
range covers both directions, it is the same wherever in it the fit lands.

| Data | Donor (receiver) | Donor, % of Tchla: low / fitted / high (median) | Range, points of Tchla | Draw correlation |
| --- | --- | --- | --- | --- |
| `Sp` | Haptophytes (Diatoms-2) | 15 / 44 / 58 | 43 | -0.99 |
| `Sm` | Prasinophytes (Chlorophytes) | 7 / 15 / 15 | 7.5 | -0.50 |
| `Sm` | Haptophytes (Diatoms-2) | 13 / 20 / 20 | 7.0 | -0.48 |

On `Sm` the reverse direction is blocked: some samples have no chlorophytes
(or no diatoms) to give back, and abundances cannot go negative.

On `Sp` the individual intervals for diatoms and haptophytes span about 53% of
Tchla, but the interval of their sum, computed within each draw with
`class_groups = list(Combined = c("Diatoms-2", "Haptophytes"))`, spans 4.7%.
Along the weakest posterior direction (all haptophyte ratios scaling together)
about 4% of the precision comes from the data (`precision$weakest_data_share`);
the rest comes from the prior.

The curvature of the data fit (`curvature`) is now recomputed at the final
ratios, and its negative eigenvalues are set to zero. On `Sp` the finite-
difference Hessian has a negative eigenvalue along Syn:Zea, a ratio on its
lower bound, where the curvature need not be positive. `"gauss_newton"`
(default) is positive semi-definite by construction. Coverage of nominal 68%
intervals in 12 synthetic datasets of 30 samples (5% noise):

| Version | Ratios constant: all / groups over 5% / under 2% | Ratios vary 20% between samples: all / over 5% / under 2% |
| --- | --- | --- |
| 3.0.0.9000 | 74 / 66 / 88 | 69 / 58 / 89 |
| `"hessian"` | 72 / 64 / 88 | 67 / 56 / 88 |
| `"gauss_newton"` | 74 / 66 / 89 | 68 / 57 / 88 |

Intervals for large groups remain too narrow, most when ratios vary between
samples, which the model does not represent; intervals for small groups are
too wide.

## Widening and single-marker classes (3.0.0.9003)
Lowering the minimum of a class's only marker pigment lets the class take
chlorophyll a with almost none of its marker, so it absorbs noise in Tchla. In
simulations based on `Sp`, widening pushed Syn:Zea and Cryptophytes:Allo to a
quarter of their minimums in 3 of 6 datasets; Syn then took 13 to 15% of Tchla
(true 0.4%) and diatoms lost up to 21 points, while the fit to the data was 3
times better than at the true ratios. Widening therefore never lowers a sole
marker's minimum unless `widen_sole_markers = TRUE`.

| Mean error in class fractions (points of Tchla) | Widening off | Widening, sole markers allowed | Widening, sole markers protected (default) |
| --- | --- | --- | --- |
| True ratios inside the bounds (8 datasets) | 1.53 | 1.56 | 1.56 |
| A quarter of true ratios outside (8 datasets) | 6.63 | 3.09 | 3.27 |
| Based on `Sp` (12 datasets) | 1.72 | 4.04 | 1.72 |

With only relative noise in the simulation, a smaller form of the same bias
remains inside the default bounds. Syn:Zea drifts to about a quarter of its true
value when Syn is nearly absent, and Syn takes about 2 points of Tchla from the
diatoms. The cause is the weight cap: trace pigments such as Zea get at most
weight 30, so a group with a small marker ratio can take chlorophyll a cheaply.
At the true ratios the abundance fit itself is unbiased (Syn +0.01, diatoms
-0.26 points).

Raising the cap removes that bias, but only when trace pigments are measured
without error. Mean error in points of Tchla:

| Simulation | Noise | Cap 30 (default) | Cap 100 | `weighting = "estimate"` |
| --- | --- | --- | --- | --- |
| `Sp`-based, 12 datasets | 5% relative | 1.82 | 0.83 | 1.03 |
| `Sp`-based, 12 datasets | 5% relative + detection limit (sd 0.002) | 1.66 | 2.02 | 2.12 |
| Random, 8 datasets | 5% relative | 1.56 | 1.55 | 2.27 |
| Random, 8 datasets | 5% relative + detection limit | 2.72 | 3.55 | 3.16 |

With detection-limit noise, which real HPLC data have, the default cap is best,
so the defaults are unchanged. Under that noise the `Sp`-based diatom plus
haptophyte sum has a mean error of 1.9 points and its interval covers the truth
in 68% of samples (nominal 68%). For data where trace pigments are far above
the detection limit, a higher `weight.upper.bound` can reduce the bias for
nearly absent groups. The full validation (scripts, figures, results) is in
`validation/` on the review branch.

## Groups that are absent (`test_absent`, 3.0.0.9005)
When a group is absent (Syn in the Southern Ocean, say) the fit still gives it
a little chlorophyll a. Pushing its marker ratio up would do the same job only
where the group is absent: the ratio is shared by all samples, so it would also
shrink the group where it is present (Syn at 5% of Tchla came out at 0.8% with
its Zea prior at the maximum). Instead, `simulated_annealing()` tests each group
under 2% of Tchla with the evidence of `compare_models()` and flags it when
the model without it has at least 10 more log evidence. By default
(`test_absent = "warn"`) flagged groups are kept with a warning: they may be
absent, or below what the inversion can resolve, and the test cannot tell
which. `test_absent = "remove"` removes them (abundance 0, uncertainty NA).

The evidence is mostly the complexity penalty. Removing a group saves
n/2 log p (26.4 for `Sp`, 34.8 for `Sm`); the change in fit decides whether
that is outweighed. On `Sp`, Syn: fit -4.4, penalty +26.4, net +22.0 (flagged).
On `Sm`, Syn: fit -43.9, penalty +34.8, net -9.1 (kept). `absent_test` reports
both parts. The penalty is an approximation (BIC-like, charging every sample)
and its calibration needs more testing; this is why removal is not the
default.

A group with a marker pigment of its own (no other group has it, e.g.
peridinin, alloxanthin) is never removed when that pigment is above
`detection_limit` in any sample; the evidence charges a group for an abundance
in every sample, so a group seen in one sample (peridinin in 1 of 29 `Sm`
samples) would otherwise lose. The table below is the evidence test alone,
before that rule (with simulated detection-limit noise, peridinin is above 0 in
every dataset, so the rule would keep dinoflagellates in all of them).

Removal in 8 `Sp`-based datasets per case (5% relative plus detection-limit
noise), and mean error over all groups (points of Tchla) with the test off and
on (threshold 10):

| True share | Dinoflagellates removed | Error off / on | Syn removed | Error off / on |
| --- | --- | --- | --- | --- |
| Absent | 8 of 8 | 1.85 / 1.87 | 5 of 8 | 1.86 / 1.87 |
| 1% of Tchla | 0 of 8 | 1.80 / 1.87 | 2 of 8 | 1.82 / 1.89 |
| 5% of Tchla | not tested (over 2%) | 1.58 / 1.62 | not tested | 1.67 / 1.71 |

A threshold of 0 removed more (every absent Syn, but also dinoflagellates at 1%
in 2 of 8), and cryptophytes at about 1% are removed in many datasets at either
threshold. The test mainly gives exact zeros for absent groups; it neither
gains nor costs accuracy overall. A group with its own marker (peridinin) is
kept whenever the marker is clearly present; a group whose marker is shared
(Zea) cannot be resolved below about 1% of Tchla and may be removed.

## Known pigment uncertainty (`pigment_sd`, 3.0.0.9009)
By default the abundance noise in the uncertainty draws has one variance for
every weighted value, estimated from the residuals. With `pigment_sd`, each
value is perturbed by its own measurement uncertainty, plus the part of the
residual variance it does not explain (model error, such as ratios that vary
between samples). The measured Tchla that abundances are scaled to, and the
measured DV chl a that Prochlorococcus is set to, are perturbed by the same
errors as in that draw's refit (fixed in 3.0.0.9010; before, DV chl a was not
perturbed and Tchla was perturbed a second time, independently).

Ten random datasets of 30 samples, half measured with 3% relative noise and half
with 20% (`validation/pigment_sd.R`):

| | Default: coverage / width | `pigment_sd`: coverage / width |
| --- | --- | --- |
| Samples with 3% noise | 58% / 4.9 | 51% / 3.5 |
| Samples with 20% noise | 47% / 4.8 | 68% / 6.7 |

(coverage of nominal 68% intervals for groups over 5% of Tchla; median width in
points of Tchla.) The noisy samples are now calibrated and the intervals rank
samples by quality. The clean samples become too narrow: their error comes
mostly from the ratios, which are still estimated with every sample counting
equally. Using the known uncertainties as weights in the fit itself would
address this.

## Weights (`weighting`)
`"bounded"` (default) uses inverse-mean weights with Tchla at `tchla_weight`
(default 1, as in `simulated_annealing_old()`). `"estimate"` sets each pigment's weight to the inverse of its
residual standard deviation, shrunk towards the inverse-mean shape. In synthetic
tests, class-fraction errors were: equal noise on all pigments, 0.014 (Tchla
weight 1), 0.017 (Tchla weight 10), 0.014 (estimated); unequal noise, 0.024,
0.027 and 0.022.

## Model comparison (`compare_models`)
Ranks sets of classes by approximate log marginal likelihood with a shared
noise level. It reliably keeps classes that are present, but can keep an absent
class and its probabilities are overconfident; treat it as evidence for keeping
a class rather than proof that one is absent.

## Clustering: which samples should share a ratio matrix (notes, 3.0.0.9011)
Exploratory tests in `validation/clustering` (40 datasets of 120 samples; mean
error in group shares, points of Tchla):

| Scenario | No clusters | `Cluster()` | Clusterwise refit | True regimes |
| --- | --- | --- | --- | --- |
| Constant ratios | 2.9 | 3.1 | 3.1 | 2.9 |
| Two regimes, independent of community | 3.8 | 4.1 | 3.7 | 3.3 |
| Regimes follow community | 5.2 | 5.1 | 4.9 | 4.8 |
| Gradient (split at the middle) | 3.2 | 3.2 | 3.3 | 3.2 |

* `Cluster()` made 2 to 4 clusters even when every sample had the same ratios,
  and was less accurate than no clustering in 78% of datasets. Its partitions
  had lower log evidence than one cluster in 36 of 40 datasets: clustering on
  pigment composition groups similar communities, not similar ratios.
* Clusterwise refit (move each sample to the ratio matrix that fits it best)
  fits noise: its partitions gained 33 log-evidence units on average when the
  ratios were constant, so evidence cannot be used to accept them, and accuracy
  barely changed.
* Log ratios between pigments found only in one group (X19hex and the Chl
  c2-MGDGs in haptophytes) do not depend on abundance. Where those pigments
  were detected in every sample and their ratios shifted between regimes,
  k-means on them recovered the regimes (90-97% of samples) in 4 of 6 datasets,
  and a held-out test kept one cluster in 5 of 6 constant datasets. The one
  false split raised the error from 1.9 to 2.8. In the general simulations,
  where the Chl c2-MGDGs are often near the detection limit, they helped little.
* Any clustering option should keep one cluster unless held-out samples, or
  independent data, show the split helps; in-sample fit and in-sample evidence
  both favour splits that fit noise.

Pooled datasets (`validation/clustering/joined.R`, 20 datasets of 120 samples):
two or three sub-datasets, each with its own ratio matrix drawn independently
within the published ranges, so ratios differ several-fold between them;
communities drawn alike or differently in each.

| Sub-datasets, communities | No clusters | `Cluster()` | `cluster_markers()` | Composition + held-out test | True sub-datasets |
| --- | --- | --- | --- | --- | --- |
| 2, different | 5.8 | 4.9 | 5.8 | 5.0 | 3.5 |
| 3, different | 5.6 | 4.3 | 5.6 | 4.8 | 3.2 |
| 2, alike | 5.3 | 4.9 | 5.3 | 5.2 | 3.1 |
| 3, alike | 6.0 | 6.2 | 5.7 | 6.0 | 3.5 |

When ratios differ this much, knowing the sub-datasets nearly halves the error,
and `Cluster()` helps (better than no clustering in 14 of 20), most when the
communities differ too, as they make the sub-datasets easy to tell apart
(86% of samples correctly grouped, against 49% for three sub-datasets with
alike communities). Testing its splits on held-out samples made it more
cautious (better in 7, worse in 1) and lost part of the gain. Most of the
remaining gap to the true sub-datasets comes from assigning samples to the
wrong cluster.

`cluster_markers()` implements the marker-ratio option this way: k-means on the
marker log ratios, 5-fold cross-validation (blocks of samples kept together if
`block` is given), held-out samples assigned to the nearest centre in
marker-ratio space, and a split kept only if its held-out loss beats one
cluster by more than `min_se = 2` standard errors. Splits that leave a cluster
smaller than `min_n` in any training fold are not tested.

## Prochlorococcus
With DV chl a in the data, the DV-carrying class is set to the measured DV chl a
and the other classes share the remaining Tchla, as in `simulated_annealing_old()`.

## Parallel clusters
`cores` fits clusters in parallel with `parallel::mclapply` (not on Windows or
with `method = "gpu"`). Results are identical to serial runs.

## cuNLS setup (`method = "cunls"`)
Install the CRAN package `reticulate` and configure it with a Python environment
containing NumPy, NVIDIA Warp and the cuNLS bindings on a CUDA-capable NVIDIA
machine. The backend uses the API at NVIDIA cuNLS commit
`44c7c8938918a8bebc2dc9719e7778a1537ed140`. Follow the
[upstream build instructions](https://github.com/nvidia-isaac/cuNLS/tree/44c7c8938918a8bebc2dc9719e7778a1537ed140)
to build and install the Python wheel. Select that interpreter before loading
the backend, for example with `reticulate::use_python("/path/to/python", required = TRUE)`.
Then call `fit_pigments(Sm, method = "cunls")`.
The GPU backend fits the full sparse graph in device memory. It uses a general
block-sparse linear solver. Its source-package integration test can be enabled
with the environment variable `PHYTOCLASS_TEST_CUNLS=true` before R CMD check.
