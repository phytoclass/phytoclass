"""Variable projection fits, with and without a prior on the pigment ratios."""
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from .checks import load_Fm, pigment_panel
from .engine import Problem
from .uncertainty import ratio_draws, resample_index

_EPS = np.finfo(float).eps


def _chunk(method, chunk_size):
    if chunk_size is not None:
        return int(chunk_size)
    return 262144 if method == "gpu" else 4096


def _device(method):
    return "cuda" if method == "gpu" else "cpu"


def _check_int(name, x):
    if not isinstance(x, (int, np.integer)) or x < 1:
        raise ValueError(f"{name} must be a positive integer.")


def _panel(S, Fmat, user_defined_min_max, do_matrix_checks, total_includes_dv, weights):
    fmat_missing = Fmat is None
    if do_matrix_checks is None:
        do_matrix_checks = fmat_missing
    if Fmat is None:
        Fmat = load_Fm()
    with np.errstate(divide="ignore"):
        return pigment_panel(S, Fmat, fmat_missing, user_defined_min_max, bool(do_matrix_checks),
                             total_includes_dv, weights)


def fit_pigments(S, Fmat=None, user_defined_min_max=None, do_matrix_checks=None,
                 method="varpro", weights=None, n_starts=4, seed=1, maxit=500,
                 chunk_size=None, total_includes_dv=True, dtype="float64"):
    """Fit class abundances and pigment ratios by bounded variable projection.

    Port of the R function ``fit_pigments()``. ``method`` is ``"varpro"`` (CPU)
    or ``"gpu"`` (CuPy). Returns a dict with ``F matrix``, ``Class abundances``,
    ``Error``, ``RMSE``, ``MAE``, ``objective``, ``weights``, ``method``,
    ``starts``, ``best_start`` and ``converged``.
    """
    if method not in ("varpro", "gpu"):
        raise ValueError("method must be 'varpro' or 'gpu'.")
    for name, x in (("n_starts", n_starts), ("maxit", maxit)):
        _check_int(name, x)
    panel = _panel(S, Fmat, user_defined_min_max, do_matrix_checks, total_includes_dv, weights)
    Sdf, Fdf = panel["S"], panel["Fmat"]
    s = Sdf.to_numpy(dtype=float)
    lower, upper, w = panel["lower"], panel["upper"], panel["weights"]
    problem = Problem(s, w, dtype, _device(method), _chunk(method, chunk_size))
    free = upper > lower
    span = (upper - lower)[free]
    rng = np.random.default_rng(seed)
    starts = [np.full(free.sum(), 0.5)]
    if free.any():
        starts += [rng.uniform(size=free.sum()) for _ in range(n_starts - 1)]
    scale = float(np.sum((s * w) ** 2)) or 1.0

    def build(par):
        F = lower.copy()
        F[free] = lower[free] + span * par
        return F

    runs, best = [], None
    for i, par in enumerate(starts, start=1):
        converged, message = True, "All ratios fixed"
        try:
            if free.any():
                cache = {}

                def fun(p):
                    key = p.tobytes()
                    if key not in cache:
                        cache.clear()
                        loss, g, _ = problem.evaluate(build(p))
                        cache[key] = (loss / scale, g[free] * span / scale)
                    return cache[key]

                opt = minimize(fun, par, jac=True, method="L-BFGS-B",
                               bounds=[(0.0, 1.0)] * len(par),
                               options=dict(maxiter=maxit, ftol=100 * _EPS, gtol=1e-9))
                par, converged, message = opt.x, bool(opt.success), str(opt.message)
            F = build(par)
            loss, _, C = problem.evaluate(F, collect=True)
        except Exception as e:  # keep other starts
            loss, F, C, converged, message = np.inf, None, None, False, str(e)
        runs.append(dict(start=i, loss=loss, converged=converged, message=message))
        if np.isfinite(loss) and (best is None or loss < best[0]):
            best = (loss, F, C, converged, i)
    runs = pd.DataFrame(runs)
    if best is None:
        raise RuntimeError("No usable fit: " + "; ".join(runs["message"].unique()))
    _, F, C, converged, best_start = best
    if not converged:
        warnings.warn(f"Best fit reached a stopping limit: {runs.loc[best_start - 1, 'message']}")
    if not np.isfinite(runs["loss"]).all():
        warnings.warn("Some starts failed; see starts['message'].")
    Fm = pd.DataFrame(F, index=Fdf.index, columns=Fdf.columns)
    Cm = pd.DataFrame(C, index=Sdf.index, columns=Fdf.index)
    error = Sdf - Cm.to_numpy() @ F
    return {
        "F matrix": Fm, "Class abundances": Cm, "Error": error,
        "RMSE": float(np.sqrt(np.mean(error.to_numpy() ** 2))),
        "MAE": error.abs().mean(axis=0),
        "objective": float(np.sum((error.to_numpy() * w) ** 2) / 2),
        "weights": pd.Series(w, index=Fdf.columns), "method": method, "starts": runs,
        "best_start": best_start, "converged": converged,
    }


def _log_det(H):
    v = np.linalg.eigvalsh(H)
    return float(np.sum(np.log(np.maximum(v, 1e-10 * np.max(np.abs(v))))))


def fit_pigments_prior(S, Fmat=None, user_defined_min_max=None, clusters=None,
                       prior_centre=None, do_matrix_checks=None, method="varpro",
                       weights=None, anneal=True, niter=100, temperature=(1.0, 0.01),
                       step=0.5, guided=0.5, n_starts=4, seed=1, maxit=500,
                       chunk_size=None, total_includes_dv=True, verbose=False,
                       dtype="float64", uncertainty=False, ndraws=1000, level=0.6827,
                       uncertainty_method="laplace", abundance_noise=True, hyper_draws=200,
                       widen_bounds=True, max_widen=2, widen_factor=2.0, widen_threshold=2.0,
                       anneal_shifts=None, anneal_subsample=300, sigma2=None, _transform=None):
    """Variable projection with an annealed, data-calibrated prior on log ratios.

    Port of the R function ``fit_pigments_prior()``. See its documentation for
    the model. Returns a dict with ``F matrix`` (DataFrame, or dict of
    DataFrames per cluster), ``F interval``, ``Class abundances``, ``Error``,
    ``RMSE``, ``prior``, ``sigma2``, ``score``, ``trace``, ``weights``,
    ``method`` and, with ``uncertainty=True``, ``uncertainty`` (lower, median,
    upper, mean and sd of every class abundance, with diagnostics).
    """
    if method not in ("varpro", "gpu"):
        raise ValueError("method must be 'varpro' or 'gpu'.")
    for name, x in (("niter", niter), ("n_starts", n_starts), ("maxit", maxit)):
        _check_int(name, x)
    if not 0 <= guided <= 1:
        raise ValueError("guided must be a probability.")
    if uncertainty_method not in ("laplace", "psis"):
        raise ValueError("uncertainty_method must be 'laplace' or 'psis'.")
    _check_int("ndraws", ndraws)
    if not 0 < level < 1:
        raise ValueError("level must be between 0 and 1.")
    if len(temperature) != 2 or min(temperature) <= 0:
        raise ValueError("temperature must be two positive numbers.")
    panel = _panel(S, Fmat, user_defined_min_max, do_matrix_checks, total_includes_dv, weights)
    Sdf, Fdf = panel["S"], panel["Fmat"]
    s = Sdf.to_numpy(dtype=float)
    lower, upper, w = panel["lower"], panel["upper"], panel["weights"]
    if clusters is None:
        clusters = np.ones(len(Sdf), dtype=int)
    clusters = np.asarray(clusters)
    if clusters.shape != (len(Sdf),) or pd.isna(clusters).any():
        raise ValueError("clusters needs one non-missing label per row of S.")
    labels = list(dict.fromkeys(clusters.tolist()))
    if anneal is None:
        anneal = True
    # With one cluster, annealing searches only the overall prior width.
    shifts = len(labels) > 1 if anneal_shifts is None else bool(anneal_shifts)
    if widen_factor <= 1 or max_widen < 0 or hyper_draws < 0:
        raise ValueError("Need widen_factor > 1, max_widen >= 0 and hyper_draws >= 0.")
    rng = np.random.default_rng(seed)

    free = upper > lower
    m = int(free.sum())
    lo = np.log(np.maximum(lower[free], 1e-3 * upper[free]))
    hi = np.log(upper[free])
    mid = (lo + hi) / 2
    s0 = (hi - lo) / 4
    partial = False
    if prior_centre is None:
        prior_centre = typical_centre(user_defined_min_max, Fdf, free)
        partial = prior_centre is not None
    if prior_centre is not None:
        pc = pd.DataFrame(prior_centre).reindex(index=Fdf.index, columns=Fdf.columns)
        given = pc.to_numpy(dtype=float)[free]
        if not partial and (not np.all(np.isfinite(given)) or np.any(given <= 0)):
            raise ValueError("prior_centre needs a positive ratio for every free entry of Fmat.")
        use = np.isfinite(given) & (given > 0)
        mid = mid.copy()
        mid[use] = np.clip(np.log(given[use]), lo[use], hi[use])

    def build(theta):
        F = lower.copy()
        F[free] = np.exp(theta)
        return F

    device, chunk = _device(method), _chunk(method, chunk_size)
    units = []
    for label in labels:
        rows = np.flatnonzero(clusters == label)
        units.append(dict(rows=rows, n=len(rows),
                          problem=Problem(s[rows], w, dtype, device, chunk)))

    def objective(u, theta, mu, sd, prior):
        loss, grad, _ = u["problem"].evaluate(build(theta))
        g = grad[free] * np.exp(theta)
        if not prior:
            return loss, g
        z = (theta - mu) / sd
        return loss / u["sigma2"] + np.sum(z ** 2) / 2, g / u["sigma2"] + z / sd

    def optimise(u, theta0, mu=None, sd=None, prior=True):
        cache = {}

        def fun(p):
            key = p.tobytes()
            if key not in cache:
                cache.clear()
                cache[key] = objective(u, p, mu, sd, prior)
            return cache[key]

        o = minimize(fun, np.clip(theta0, lo, hi), jac=True, method="L-BFGS-B",
                     bounds=list(zip(lo, hi)),
                     options=dict(maxiter=maxit, ftol=1e5 * _EPS, gtol=0.0))
        return o.x, float(o.fun)

    def data_hessian(u, theta):
        h = 1e-4
        g0 = objective(u, theta, None, None, False)[1]
        H = np.empty((m, m))
        for j in range(m):
            e = np.zeros(m)
            e[j] = h if theta[j] + h <= hi[j] else -h
            H[:, j] = (objective(u, theta + e, None, None, False)[1] - g0) / e[j]
        return (H + H.T) / 2

    if m == 0:
        for u in units:
            u.update(theta=np.zeros(0), sigma2=np.nan, post=None)
        return _prior_result(units, build, Sdf, Fdf, w, lower, upper, free, mid, s0,
                             dict(delta=np.zeros(0), logtau=0.0), np.nan, None, method, labels)

    dof_free = s.shape[1] - Fdf.shape[0]
    if sigma2 is not None:
        sigma2 = np.broadcast_to(np.asarray(sigma2, dtype=float), (len(units),)).copy()
        if not np.all(np.isfinite(sigma2)) or np.any(sigma2 <= 0):
            raise ValueError("sigma2 must be positive, one per cluster.")

    def score_prior(hyper, units):
        mu = mid + hyper["delta"] * s0
        sd = s0 * np.exp(hyper["logtau"])
        total = -np.sum(hyper["delta"] ** 2) / 2 - (hyper["logtau"] / np.log(2)) ** 2 / 2
        out = []
        for u in units:
            u = dict(u)
            theta, f = optimise(u, u["theta"], mu, sd)
            if u["H"] is None or np.max(np.abs(theta - u["H_at"])) > 0.1:
                u["H"] = data_hessian(u, theta)
                u["H_at"] = theta
            post = u["H"] / u["sigma2"] + np.diag(1 / sd ** 2)
            u.update(theta=theta, post=post)
            total -= f + _log_det(post) / 2 + np.sum(np.log(sd))
            out.append(u)
        return total, out

    def run_fit(base, warm=None, hyper0=None, n_iter=niter):
        """Unpenalised starts, penalised fit and prior annealing for the current bounds."""
        units = [dict(u) for u in base]
        # Deterministic starts (Halton points within the bounds), as in R; after a
        # widening, the previous solution and the prior centre.
        starts = [mid] + [lo + halton_point(i, m) * (hi - lo) for i in range(1, n_starts)]
        for ui, u in enumerate(units):
            best = None
            u["candidates"] = []
            for start in (starts if warm is None else [warm[ui], mid]):
                theta, f = optimise(u, start, prior=False)
                u["candidates"].append(theta)
                if best is None or f < best[1]:
                    best = (theta, f)
            dof = u["n"] * dof_free - m
            if dof < 1:
                warnings.warn("Fewer observations than parameters in a cluster; its noise "
                              "variance is a rough estimate.")
                dof = max(1, u["n"] * s.shape[1] / 2)
            s2 = max(2 * best[1] / dof, _EPS) if sigma2 is None else sigma2[ui]
            u.update(sigma2=s2, theta=best[0], H=None, H_at=None, post=None)
        # Start the penalised fit from the prior centre and every unpenalised
        # result, and keep the best.
        # After a widening, also start from the previous solution under the
        # previous prior, so a wider round starts from a solution at least as good.
        mu0 = mid if hyper0 is None else mid + hyper0["delta"] * s0
        sd0 = s0 if hyper0 is None else s0 * np.exp(hyper0["logtau"])
        for ui, u in enumerate(units):
            starts_p = [mid] + u.pop("candidates") + ([warm[ui]] if warm is not None else [])
            fits = [optimise(u, th, mu0, sd0) for th in starts_p]
            u["theta"] = min(fits, key=lambda r: r[1])[0]
        hyper = (dict(delta=np.zeros(m), logtau=0.0) if hyper0 is None
                 else dict(delta=hyper0["delta"].copy(), logtau=hyper0["logtau"]))
        score, state = score_prior(hyper, units)
        best = (hyper, score, state)
        trace = None
        if anneal:
            t0, t1 = temperature
            temps = t0 * (t1 / t0) ** (np.arange(n_iter) / max(1, n_iter - 1))
            rows = []
            # ratios of the current state at each step (mean over clusters), for a
            # convergence plot like that of the original R function
            path = [np.exp(np.mean([u["theta"] for u in state], axis=0))]
            for it in range(n_iter):
                proposal = dict(delta=hyper["delta"].copy(), logtau=hyper["logtau"])
                if not shifts:
                    proposal["logtau"] = float(np.clip(proposal["logtau"] + rng.normal(0, 0.3),
                                                       np.log(0.25), np.log(4)))
                elif rng.uniform() < guided:
                    target = np.mean([u["theta"] for u in state], axis=0)
                    towards = (target - (mid + hyper["delta"] * s0)) / s0
                    proposal["delta"] = np.clip(hyper["delta"] + rng.uniform(0.3, 1) * towards, -3, 3)
                else:
                    pick = rng.choice(m, size=min(m, int(rng.integers(1, 4))), replace=False)
                    proposal["delta"][pick] = np.clip(
                        proposal["delta"][pick] + rng.normal(0, step, len(pick)), -3, 3)
                if shifts and rng.uniform() < 0.25:
                    proposal["logtau"] = float(np.clip(proposal["logtau"] + rng.normal(0, 0.3),
                                                       np.log(0.25), np.log(4)))
                cand_score, cand_state = score_prior(proposal, state)
                gain = cand_score - score
                accepted = gain >= 0 or rng.uniform() < np.exp(gain / temps[it])
                if accepted:
                    hyper, score, state = proposal, cand_score, cand_state
                    if score > best[1]:
                        best = (hyper, score, state)
                rows.append(dict(iter=it + 1, temperature=temps[it], score=score,
                                 accepted=accepted, best=best[1]))
                path.append(np.exp(np.mean([u["theta"] for u in state], axis=0)))
                if verbose and (it + 1) % 25 == 0:
                    print(f"iteration {it + 1}  T {temps[it]:.3g}  score {score:.4f}  "
                          f"best {best[1]:.4f}")
            trace = pd.DataFrame(rows)
            trace.attrs["ratios"] = np.array(path)
        return best, trace

    # Fit; widen any bound the fit presses on (factor widen_factor, up to
    # max_widen rounds) and keep the widening only if the marginal likelihood
    # rises by at least widen_threshold.
    # Search the prior on a random subsample of large clusters, then refit all
    # samples with the chosen prior and bounds.
    if not anneal_subsample >= 30:
        raise ValueError("anneal_subsample must be at least 30 (np.inf for no subsampling).")
    sigma2_user = sigma2
    full_units = units
    subsampled = [u["n"] > anneal_subsample for u in units]
    units = []
    for u in full_units:
        if u["n"] <= anneal_subsample:
            units.append(u)
            continue
        rows = np.sort(rng.choice(u["rows"], int(anneal_subsample), replace=False))
        units.append(dict(rows=rows, n=len(rows), problem=Problem(s[rows], w, dtype, device, chunk)))
    table_min, table_max = lower[free].copy(), upper[free].copy()
    widened = np.zeros(m, dtype=int)
    previous = None
    for rnd in range(max_widen + 1):
        if previous is None:
            best, trace = run_fit(units)
        else:
            best, trace = run_fit(units, warm=[u["theta"] for u in previous[0][2]],
                                  hyper0=previous[0][0], n_iter=int(np.ceil(niter / 2)))
        if previous is not None and best[1] - previous[0][1] < widen_threshold:
            (best, trace), lo, hi, widened = previous[0:2], previous[2], previous[3], previous[4]
            break
        if not widen_bounds or rnd == max_widen:
            break
        thetas = np.array([u["theta"] for u in best[2]])
        tol = 1e-6 * (hi - lo)
        at_lo = np.any(thetas <= lo + tol, axis=0)
        at_hi = np.any(thetas >= hi - tol, axis=0)
        if not np.any(at_lo | at_hi):
            break
        previous = (best, trace, lo.copy(), hi.copy(), widened.copy())
        if sigma2 is None:  # keep scores comparable across rounds
            sigma2 = np.array([u["sigma2"] for u in best[2]])
        lo = np.where(at_lo, lo - np.log(widen_factor), lo)
        hi = np.where(at_hi, hi + np.log(widen_factor), hi)
        widened = widened + (at_lo | at_hi)
        if verbose:
            print(f"Widening {int(np.sum(at_lo | at_hi))} ratio bound(s) hit by the fit.")
    if any(subsampled):
        refit = []
        for i, (u, fitted) in enumerate(zip(full_units, best[2])):
            if not subsampled[i]:
                refit.append(fitted)
                continue
            u = dict(u, sigma2=1.0, H=None, H_at=None, post=None)
            if sigma2_user is None:
                _, f0 = optimise(u, fitted["theta"], prior=False)
                u["sigma2"] = max(2 * f0 / max(1, u["n"] * dof_free - m), _EPS)
            else:
                u["sigma2"] = float(np.broadcast_to(np.asarray(sigma2_user, dtype=float), (len(full_units),))[i])
            u["theta"] = fitted["theta"]
            refit.append(u)
        f_score, f_state = score_prior(best[0], refit)
        best = (best[0], f_score, f_state)
    lower = lower.copy()
    upper = upper.copy()
    lower[free] = np.minimum(lower[free], np.exp(lo))
    upper[free] = np.maximum(upper[free], np.exp(hi))
    final = np.array([u["theta"] for u in best[2]])
    tol = 1e-6 * (hi - lo)
    bounds = pd.DataFrame({
        "class": np.array(Fdf.index)[np.nonzero(free)[0]],
        "pigment": np.array(Fdf.columns)[np.nonzero(free)[1]],
        "min": table_min, "max": table_max, "min_used": np.exp(lo), "max_used": np.exp(hi),
        "widened": widened,
        "at_bound": np.any((final <= lo + tol) | (final >= hi - tol), axis=0)})

    hyper, score, state = best
    mu = mid + hyper["delta"] * s0
    sd = s0 * np.exp(hyper["logtau"])
    result = _prior_result(state, build, Sdf, Fdf, w, lower, upper, free, mu, sd, hyper,
                           score, trace, method, labels)
    result["bounds"] = bounds

    # Sample the prior settings at temperature 1 so that intervals mix over
    # plausible priors (symmetric random-walk moves only).
    hyper_states = [dict(mu=mu, sd=sd, units=state)]
    hyper_weights = None
    if uncertainty and anneal and hyper_draws > 0 and uncertainty_method == "laplace" and not shifts:
        # One hyperparameter (the prior width): integrate over a grid, weighted
        # by marginal likelihood, instead of sampling it.
        states, scores = [], []
        for lt in np.linspace(np.log(0.25), np.log(4), 13):
            hg = dict(delta=hyper["delta"].copy(), logtau=float(lt))
            g_score, g_state = score_prior(hg, state)
            states.append(dict(mu=mid + hg["delta"] * s0, sd=s0 * np.exp(lt), units=g_state))
            scores.append(g_score)
        gw = np.exp(np.array(scores) - max(scores))
        keep = gw / gw.sum() > 1e-3
        hyper_states = [st for st, k in zip(states, keep) if k]
        hyper_weights = gw[keep] / gw[keep].sum()
        result["hyper_samples"] = len(hyper_states)
    elif uncertainty and anneal and hyper_draws > 0 and uncertainty_method == "laplace":
        def reflect(x, a, b):
            x = np.where(x < a, 2 * a - x, x)
            return np.where(x > b, 2 * b - x, x)
        h, cur_score, cur_state = hyper, score, state
        hyper_states = []
        burn = hyper_draws // 4
        for it in range(hyper_draws):
            prop = dict(delta=h["delta"].copy(), logtau=h["logtau"])
            if shifts:
                pick = rng.choice(m, size=min(m, int(rng.integers(1, 4))), replace=False)
                prop["delta"][pick] = reflect(prop["delta"][pick] + rng.normal(0, step / 2, len(pick)),
                                              -3, 3)
            if not shifts or rng.uniform() < 0.25:
                prop["logtau"] = float(reflect(prop["logtau"] + rng.normal(0, 0.15),
                                               np.log(0.25), np.log(4)))
            c_score, c_state = score_prior(prop, cur_state)
            if np.log(rng.uniform()) < c_score - cur_score:
                h, cur_score, cur_state = prop, c_score, c_state
            if it >= burn:
                hyper_states.append(dict(mu=mid + h["delta"] * s0, sd=s0 * np.exp(h["logtau"]),
                                         units=cur_state))
        result["hyper_samples"] = len(hyper_states)

    if uncertainty:
        transform = _transform if _transform is not None else (lambda C, rows: C)
        q = [(1 - level) / 2, 0.5, (1 + level) / 2]
        k = len(Fdf)
        out = {name: np.full((len(Sdf), k), np.nan) for name in ("lower", "median", "upper", "mean", "sd")}
        ks, esss = [], []
        seeds = rng.integers(0, 2 ** 31 - 1, len(state))
        intervals = {}
        reflected = False
        for ci, (u, label, sd_seed) in enumerate(zip(state, labels, seeds)):
            urng = np.random.default_rng(int(sd_seed))
            pick = (np.zeros(ndraws, dtype=int) if len(hyper_states) == 1
                    else urng.choice(len(hyper_states), ndraws, p=hyper_weights)
                    if hyper_weights is not None
                    else urng.integers(0, len(hyper_states), ndraws))
            parts, kk_all, ess_all = [], [], []
            for j in np.unique(pick):
                hs = hyper_states[j]
                uj = hs["units"][ci]
                nj = int(np.sum(pick == j))
                th, wts, kk, ess = ratio_draws(
                    uj["theta"], uj["post"],
                    lambda t, uj=uj, hs=hs: -objective(uj, t, hs["mu"], hs["sd"], True)[0],
                    lo, hi, max(nj, 10), uncertainty_method, float(np.min(1 / hs["sd"] ** 2)), urng)
                keep = resample_index(wts, urng)[:nj] if uncertainty_method == "psis" else np.arange(nj)
                parts.append(th[keep])
                kk_all.append(kk)
                ess_all.append(ess)
            theta = np.vstack(parts)
            reflected = reflected or any(e == -1.0 for e in ess_all)
            ess_all = [np.nan if e == -1.0 else e for e in ess_all]
            ks.append(np.nanmax(kk_all) if np.any(np.isfinite(kk_all)) else np.nan)
            esss.append(np.nansum(ess_all) if np.any(np.isfinite(ess_all)) else np.nan)
            noise_sd = np.sqrt(u["sigma2"])
            block = max(1, int(5e6 // (k * ndraws)))
            for first in range(0, u["n"], block):
                rows = u["rows"][first:first + block]
                sub_problem = u["problem"] if block >= u["n"] else Problem(
                    s[rows], w, dtype, device, chunk)
                X = np.empty((len(rows), k, ndraws))
                for d in range(ndraws):
                    F = build(theta[d])
                    _, _, C = sub_problem.evaluate(F, collect=True)
                    if abundance_noise:
                        design = (F * w).T
                        y = design @ C.T + noise_sd * urng.standard_normal((design.shape[0], len(rows)))
                        C = sub_problem.solve(F, y).T
                    X[:, :, d] = transform(C, rows)
                qs = np.quantile(X, q, axis=2)
                out["lower"][rows], out["median"][rows], out["upper"][rows] = qs
                out["mean"][rows] = X.mean(axis=2)
                out["sd"][rows] = X.std(axis=2)
            fq = np.quantile(np.exp(theta), [q[0], q[2]], axis=0)
            Fh = build(u["theta"])
            lo_i, hi_i, sd_i = Fh.copy(), Fh.copy(), np.zeros_like(Fh)
            lo_i[free], hi_i[free] = fq[0], fq[1]
            sd_i[free] = np.exp(theta).std(axis=0)
            frame = lambda a: pd.DataFrame(a, index=Fdf.index, columns=Fdf.columns)
            intervals[label] = dict(lower=frame(lo_i), upper=frame(hi_i), sd=frame(sd_i))
        result["F interval"] = intervals[labels[0]] if len(labels) == 1 else intervals
        if reflected:
            warnings.warn("The posterior presses on a ratio bound in some clusters; their interval "
                          "draws were reflected into the bounds (see the bounds table, or raise "
                          "max_widen).")
        if uncertainty_method == "psis" and np.nanmax(np.asarray(ks, dtype=float)) > 0.7:
            warnings.warn("PSIS diagnostic k > 0.7 for some clusters; the importance weights are "
                          "unreliable there. Use uncertainty_method='laplace'.")
        unc = {name: pd.DataFrame(v, index=Sdf.index, columns=Fdf.index) for name, v in out.items()}
        unc.update(level=level, method=uncertainty_method, ndraws=ndraws,
                   k=pd.Series(ks, index=labels), ess=pd.Series(esss, index=labels))
        result["uncertainty"] = unc
    return result


def halton_point(i, m):
    """Point i of the Halton sequence in m dimensions."""
    primes, k = [], 2
    while len(primes) < m:
        if all(k % p for p in primes if p * p <= k):
            primes.append(k)
        k += 1
    out = []
    for b in primes:
        f, r, n = 1.0, 0.0, i
        while n > 0:
            f /= b
            r += f * (n % b)
            n //= b
        out.append(r)
    return np.array(out)


def typical_centre(min_max, Fdf, free):
    """Prior centre from an optional 'typical' column of the bounds table."""
    from .checks import load_min_max
    tab = load_min_max() if min_max is None else pd.DataFrame(min_max)
    cols = [c for c in tab.columns if str(c).lower() == "typical"]
    if not cols:
        return None
    lookup = {(r[0], r[1]): r[2] for r in tab[[tab.columns[0], tab.columns[1], cols[0]]]
              .itertuples(index=False)}
    centre = np.zeros(Fdf.shape)
    for i, cls in enumerate(Fdf.index):
        for j, pig in enumerate(Fdf.columns):
            if Fdf.iat[i, j] > 0:
                v = pd.to_numeric(pd.Series([lookup.get((cls, pig), np.nan)]), errors="coerce")[0]
                centre[i, j] = v if np.isfinite(v) else 0
    if not np.any(centre[free] > 0):
        return None
    return pd.DataFrame(centre, index=Fdf.index, columns=Fdf.columns)


def _prior_result(units, build, Sdf, Fdf, w, lower, upper, free, mu, sd, hyper, score, trace,
                  method, labels):
    s = Sdf.to_numpy(dtype=float)
    C = np.zeros((len(Sdf), len(Fdf)))
    error = s.copy()
    per = {}
    for u, label in zip(units, labels):
        F = build(u["theta"])
        _, _, Cu = u["problem"].evaluate(F, collect=True)
        C[u["rows"]] = Cu
        error[u["rows"]] = s[u["rows"]] - Cu @ F
        lo_i, hi_i = F.copy(), F.copy()
        if u.get("post") is not None:
            post_sd = np.sqrt(np.maximum(np.diag(np.linalg.inv(u["post"])), 0))
            lo_i[free] = np.exp(u["theta"] - 1.96 * post_sd)
            hi_i[free] = np.exp(u["theta"] + 1.96 * post_sd)
        frame = lambda a: pd.DataFrame(a, index=Fdf.index, columns=Fdf.columns)
        per[label] = (frame(F), dict(lower=frame(np.maximum(lo_i, lower)),
                                     upper=frame(np.minimum(hi_i, upper))))
    centre = np.zeros(lower.shape)
    sd_log = np.zeros(lower.shape)
    centre[free] = np.exp(mu)
    sd_log[free] = sd
    single = len(per) == 1
    first = next(iter(per.values()))
    err = pd.DataFrame(error, index=Sdf.index, columns=Sdf.columns)
    return {
        "F matrix": first[0] if single else {k: v[0] for k, v in per.items()},
        "F interval": first[1] if single else {k: v[1] for k, v in per.items()},
        "Class abundances": pd.DataFrame(C, index=Sdf.index, columns=Fdf.index),
        "Error": err,
        "RMSE": float(np.sqrt(np.mean(error ** 2))),
        "prior": dict(centre=pd.DataFrame(centre, index=Fdf.index, columns=Fdf.columns),
                      sd_log=pd.DataFrame(sd_log, index=Fdf.index, columns=Fdf.columns),
                      shift=np.asarray(hyper["delta"]), width=float(np.exp(hyper["logtau"]))),
        "sigma2": pd.Series([u["sigma2"] for u in units], index=labels),
        "score": score, "trace": trace, "weights": pd.Series(w, index=Fdf.columns),
        "method": method,
    }
