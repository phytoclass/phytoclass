# Which samples should share a ratio matrix? (exploratory, 3.0.0.9011)

Not part of the package. Scripts and results behind the clustering notes in
`inst/SOLVERS.md`.

* `simlib.R`: 120-sample datasets, eight groups of `Fm`, 5% relative noise plus
  detection-limit noise (sd 0.002). Scenarios: `constant` (one ratio matrix),
  `independent` (two regimes, independent of community), `linked` (regime
  follows community type), `gradient` (ratios change continuously). Regime
  shifts are random log shifts of every ratio (sd 0.4), clipped to the bounds.
* `cluslib.R`: candidate partitions (current `Cluster()`, marker log ratios,
  residual PCs, clusterwise refit), log-evidence scoring against one cluster,
  and a held-out test (`cv_features`).
* `bench.R` (2 x ~70 min): `bench_results.csv`, 40 datasets, with and without
  the Chl c2-MGDG pigments.
* `joined.R` (2 x ~25 min): `joined_results.csv`, pooled datasets with a different ratio matrix per sub-dataset.
* `fav.R` (2 x ~15 min): `marker_results.csv`, a case favourable to marker
  ratios (haptophytes in every sample, MGDG pigments well above detection).

The package function `cluster_markers()` (3.0.0.9011) is the marker-ratio
option with the held-out test of `cv_features()`; its tests use one `fav.R`
dataset (`tests/data/two_regimes.csv`).
