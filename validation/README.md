# Validation of phytoclass 3.0.0.9003 and later

Scripts and figures used to check the new solver, its uncertainty and the
identifiability diagnostics. Run them from this folder with the branch
installed (`R CMD INSTALL ..`; Python: `pip install -e ../python`). Excluded from
the R package build.

| Step | Script | Output | Time (2 cores) |
| --- | --- | --- | --- |
| 1 | `Rscript make_truth_sp.R` | `truth_sp.rds` (the fit to `Sp`, used as truth) | 10 s |
| 2 | `Rscript simulate.R rand` and `Rscript simulate.R sp` | `gen_rand.rds`, `gen_sp.rds` | 45 min, 5 min |
| 3 | `Rscript sp_shift.R` | `shift.rds` | 4 min |
| 4 | `Rscript figures_synthetic.R` | `figures/fig_syn*.png` | 1 min |
| 5 | `Rscript real_data.R` then `Rscript figures_real.R` | `real.rds`, `out/*.csv`, `figures/fig_real*.png`, `figures/real_*` | 2 min |
| 6 | `python compare_python_r.py` (after step 5) | R and Python outputs compared on `Sm` and `Sp` | 1 min |
| 7 | `Rscript absent_test.R Syn` and `Rscript absent_test.R Dinoflagellates-1` | accuracy of `test_absent` (see `inst/SOLVERS.md`) | 20 min each |
| 8 | `Rscript figures_absent.R` (after step 7) | `figures/fig_absent*.png`: outcome on `Sm` and `Sp`, the `Sm` peridinin case, calibration, evidence split | 1 min |
| 9 | `Rscript pigment_sd.R` then `Rscript figures_pigment_sd.R` | calibration of `pigment_sd`, `figures/fig_pigment_sd.png` | 20 min |
| 10 | `Rscript prochlorococcus_uncertainty.R` | median relative sd of Prochlorococcus on `Sp` for three DV chl a / Tchla uncertainty settings (expected 20%, 0%, 20%) | 3 min |

Simulated data use 5% relative noise on every pigment plus normal noise of
sd 0.002 (concentration units) for the detection limit, truncated at zero.

## Results (3.0.0.9003; synthetic runs made before `test_absent` was added in 3.0.0.9005)

Random datasets (24 of 30 samples, 8 groups, ratios drawn within `min_max`):

| | `simulated_annealing()` | `simulated_annealing_old()` |
| --- | --- | --- |
| Mean error, constant ratios (points of Tchla) | 3.1 | 3.5 |
| Mean error, ratios varying 20% between samples | 3.8 | 4.7 |
| Time per dataset (new includes uncertainty) | 9 s | 46 s |

Coverage of the reported interval (default +/- 1 sd, nominal 68%):

| | Coverage |
| --- | --- |
| Groups over 5% of Tchla, constant ratios | 70% |
| Groups over 5%, ratios varying between samples | 59% |
| Groups under 2% | 85% |
| All | 72% |
| `Sp`-based, diatoms + haptophytes (`class_groups`) | 68% |
| `Sp`-based, other groups over 5% | 82% |

`Sp` shift test (`sp_shift.R`): the true haptophyte share was placed at the low
end, the middle and the high end of the range that fits every pigment
identically (15%, 44%, 57% of Tchla). The fit gave 39% each time, the
identifiability warning fired in all 18 fits, the range from `trade_limits()`
was 16% to 58%, and the diatom plus haptophyte sum had a mean error of 1.9
points with 65% coverage.

Python against R (`compare_python_r.py`): class abundances agree to 0.005
points of Tchla, ratios to 0.12%, the identifiability tables are identical, and
sd and correlations differ only by the random draws (sd ratio 0.99 to 1.02,
correlations within 0.05).
