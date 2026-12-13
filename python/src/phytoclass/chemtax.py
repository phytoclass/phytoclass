"""CHEMTAX-style factorisation, for comparison with the other methods."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from .annealing import _rescaler, phyto_figure, sa_new_prepare, sa_new_weights
from .checks import pigment_panel
from .engine import Problem


def chemtax(S, Fmat=None, seed_ratios=None, user_defined_min_max=None, do_matrix_checks=True,
            ratio_limit=5.0, n_runs=60, keep=6, spread=0.35, optimizer="descent", maxit=1000,
            weight_upper_bound=30, tchla_weight=1.0, total_includes_dv=True, seed=1,
            verbose=False, plot=True):
    """CHEMTAX approach (Mackey et al. 1996) with randomised seeds (Wright et al. 2009).

    Port of the R function ``chemtax()``. Ratios start from ``seed_ratios``
    (default: geometric midpoint of each min/max range), are improved by
    steepest descent on the weighted residuals with NNLS abundances, and may
    move within a factor ``ratio_limit`` of the seed. ``n_runs`` starts are made
    from copies of the seed randomised by up to ``spread`` (the first is the seed
    itself); the ratio matrices of the ``keep`` best runs are averaged. Data are
    normalised and weighted as in ``simulated_annealing_new()``, and class
    abundances are scaled to Tchla (a DV chl a carrier is set to DV chl a).

    The result depends on the seed: without literature seed ratios it can differ
    a lot from run to run of seeds, and in synthetic tests it recovered class
    fractions less accurately than ``simulated_annealing_new()``.
    """
    if optimizer not in ("descent", "lbfgs"):
        raise ValueError("optimizer must be 'descent' or 'lbfgs'.")
    if not ratio_limit > 1:
        raise ValueError("ratio_limit must be greater than 1.")
    if not 0 <= spread < 1:
        raise ValueError("spread must be between 0 and 1.")
    if not 1 <= keep <= n_runs:
        raise ValueError("Need 1 <= keep <= n_runs.")
    rng = np.random.default_rng(seed)
    prep = sa_new_prepare(S, Fmat, do_matrix_checks, None)
    w = sa_new_weights(prep, weight_upper_bound, tchla_weight)
    panel = pigment_panel(prep["S_norm"], prep["Fmat"], False, user_defined_min_max, False,
                          total_includes_dv, w)
    Fdf = panel["Fmat"]
    lower, upper = panel["lower"], panel["upper"]
    free = upper > lower
    if seed_ratios is None:
        seedF = lower.copy()
        seedF[free] = np.sqrt(np.maximum(lower[free], 1e-3 * upper[free]) * upper[free])
    else:
        sr = pd.DataFrame(seed_ratios)
        if not set(Fdf.index) <= set(sr.index) or not set(Fdf.columns) <= set(sr.columns):
            raise ValueError("seed_ratios needs the class and pigment names of Fmat.")
        seedF = sr.loc[Fdf.index, Fdf.columns].to_numpy(dtype=float)
        if not np.all(np.isfinite(seedF[free])) or np.any(seedF[free] <= 0):
            raise ValueError("seed_ratios must be positive for every free ratio.")
        seedF = np.where(free, seedF, lower)
    lo = np.log(seedF[free] / ratio_limit)
    hi = np.log(seedF[free] * ratio_limit)
    s = prep["S_norm"].to_numpy(dtype=float)
    problem = Problem(s, w)

    def build(theta):
        F = lower.copy()
        F[free] = np.exp(theta)
        return F

    def fg(theta):
        loss, grad, _ = problem.evaluate(build(theta))
        return loss, grad[free] * np.exp(theta)

    def descent(theta):
        f, g = fg(theta)
        eta, it, hist = 0.1, 0, [f]
        while it < maxit and eta > 1e-7:
            it += 1
            if np.all(g == 0):
                break
            cand = np.clip(theta - eta * g / np.max(np.abs(g)), lo, hi)
            fc, gc = fg(cand)
            if fc < f:
                theta, f, g = cand, fc, gc
                eta = min(eta * 1.5, 1.0)
                hist.append(f)
                if len(hist) > 21 and (hist[-21] - hist[-1]) / hist[-1] < 1e-7:
                    break
            else:
                eta /= 2
        return theta, f, it

    def lbfgs(theta):
        o = minimize(fg, theta, jac=True, method="L-BFGS-B", bounds=list(zip(lo, hi)),
                     options=dict(maxiter=maxit))
        return o.x, float(o.fun), int(o.nit)

    centre = np.log(seedF[free])
    runs = []
    for r in range(n_runs):
        start = centre if r == 0 else np.clip(
            centre + np.log(rng.uniform(1 - spread, 1 + spread, centre.size)), lo, hi)
        if centre.size == 0:
            runs.append((centre, problem.evaluate(lower)[0], 0))
        else:
            runs.append(descent(start) if optimizer == "descent" else lbfgs(start))
        if verbose and (r + 1) % 10 == 0:
            print(f"run {r + 1} of {n_runs}")
    losses = np.array([r[1] for r in runs])
    best = np.argsort(losses, kind="stable")[:keep]
    Fbar = np.mean([build(runs[i][0]) for i in best], axis=0)
    _, _, C = problem.evaluate(Fbar, collect=True)
    error = s - C @ Fbar
    C = _rescaler(prep, total_includes_dv)(C, np.arange(len(s)))
    index = prep["S"].index
    abundances = pd.DataFrame(C, index=index, columns=Fdf.index)
    err = pd.DataFrame(error, index=index, columns=Fdf.columns)
    rows, cols = np.nonzero(free)
    limits = pd.DataFrame({
        "class": Fdf.index[rows], "pigment": Fdf.columns[cols], "seed": seedF[free],
        "lower": np.exp(lo), "upper": np.exp(hi), "estimate": Fbar[free],
        "at_limit": (Fbar[free] <= np.exp(lo) * (1 + 1e-6)) | (Fbar[free] >= np.exp(hi) * (1 - 1e-6))})
    return {
        "F matrix": pd.DataFrame(Fbar, index=Fdf.index, columns=Fdf.columns),
        "RMSE": float(np.sqrt(np.mean(error ** 2))),
        "Weighted RMSE": float(np.sqrt(np.mean((error * w) ** 2))),
        "Class abundances": abundances,
        "Figure": phyto_figure(abundances) if plot else None,
        "MAE": err.abs().mean(axis=0),
        "Error": err,
        "weights": pd.Series(w, index=Fdf.columns),
        "seed ratios": pd.DataFrame(seedF, index=Fdf.index, columns=Fdf.columns),
        "limits": limits,
        "runs": pd.DataFrame({"run": np.arange(1, n_runs + 1), "loss": losses,
                              "iterations": [r[2] for r in runs],
                              "averaged": np.isin(np.arange(n_runs), best)}),
    }
