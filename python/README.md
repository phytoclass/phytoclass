# phytoclass (Python)

Phytoplankton class abundances from HPLC pigment data. This is the Python port
of the variable projection solvers in the R package
[phytoclass](https://cran.r-project.org/package=phytoclass):

- `simulated_annealing()`: the main function, matching the R `simulated_annealing()`,
  with the same data preparation as the original R algorithm (matrix checks, unit row sums, bounded
  weights) and the same outputs (`F matrix`, `RMSE`, `condition number`,
  `Class abundances`, `Figure`, `MAE`, `Error`), plus ratio intervals and the
  selected prior.
- `fit_pigments_prior()`: variable projection with a Gaussian prior on log
  pigment ratios. With several clusters, simulated annealing searches the
  shared prior, scored by its Laplace-approximated marginal likelihood.
- `fit_pigments()`: bounded variable projection without a prior.
- `compare_models()`: ranks sets of classes (for example with and without
  Syn) by approximate log marginal likelihood. It reliably keeps classes that
  are present, but its probabilities are overconfident.

As in the R package from 3.0.0.9000, the main function is
`simulated_annealing()`; `simulated_annealing_new()` is kept as an alias. The
original R algorithm (`simulated_annealing_old()` in R) is not ported.

Options of `simulated_annealing()`:

- Annealing over the prior is always on (the overall prior width for one
  cluster; also a centre per ratio when clusters are pooled). Bounds that a
  fitted ratio presses on are widened (factor 2, up to two rounds) when that
  raises the marginal likelihood by at least 2; `bounds` in the output lists the
  bounds used.

- `uncertainty=True` adds 95% intervals for every class abundance
  (`Class abundances lower` / `upper`). Ratios are drawn from the Laplace
  approximation, truncated to the bounds, and the abundances are refitted for
  each draw with residual noise, mixing over prior settings sampled after
  annealing. In synthetic tests the nominal 95% intervals covered the truth
  91% of the time (95% when a quarter of the true ratios lay outside the
  bounds).
- `weighting="estimate"` learns each pigment's weight from its residual noise
  instead of the inverse-mean rule with a fixed Tchla weight.
- A `typical` column in the bounds table sets the prior centre for each ratio.
- With DV chl a in the data, Prochlorococcus is set to the measured DV chl a.

## Install

```bash
pip install .            # CPU
pip install .[gpu]       # adds CuPy for NVIDIA GPUs (CUDA 12)
```

## Use

```python
import phytoclass as pc

res = pc.simulated_annealing(pc.load_Sm())
res["Class abundances"]          # pandas DataFrame, rows sum to Tchla
res["Figure"].savefig("classes.png")

# Several clusters sharing one annealed prior
res = pc.simulated_annealing(S, clusters=labels)
res["converge_plot"]

# Large data on a GPU
res = pc.simulated_annealing(S, method="gpu")
```

`S` is a pandas DataFrame of concentrations with pigment column names (the R
names, e.g. `Fuco`, `X19hex`, `Tchla`). Built-in data: `load_Fm()`,
`load_Fp()`, `load_Sm()`, `load_Sp()`, `load_min_max()`.

## Agreement with R

With `anneal=False` the R and Python versions solve the same problem and agree
to about 1e-5 in class abundances on the built-in data. Annealing (the default)
uses each language's own random number generator, so annealed runs follow
different paths and agree closely but not to the digit (within 0.003 mg m-3 on
the built-in data). Where
the data cannot separate two classes (equal loss for different splits),
`fit_pigments()` without a prior can return different splits in the two
languages; the prior fits do not have this problem.

Parallel fitting of clusters (`cores` in R) is not available in Python.

On the CPU, problems up to 2,000 samples per cluster are solved sample by
sample; larger ones, and all GPU runs, use an exact batched solve that supports
up to 14 classes.

## CHEMTAX-style comparison

`chemtax()` re-implements the CHEMTAX approach (steepest descent on the
ratios with NNLS abundances, ratio limits of seed/5 to seed x 5, 60 starts
randomised +-35% around the seed and the best 6 averaged) on the same data
preparation and weights, for comparison:

```python
r = pc.chemtax(Sm)                       # seed: geometric midpoint of min_max
r = pc.chemtax(Sm, seed_ratios=my_seed)  # literature seed ratios
```

Its result depends on the seed; see `inst/SOLVERS.md` in the R package for the
comparison with the other methods.
