"""compare_models(): rank sets of classes by approximate marginal likelihood."""
import numpy as np
import pandas as pd

from .annealing import estimate_weights, sa_new_prepare, sa_new_weights
from .fit import fit_pigments_prior


def compare_models(S, models, Fmat=None, user_defined_min_max=None, do_matrix_checks=True,
                   clusters=None, prior_centre=None, anneal=True, niter=100, weighting="bounded",
                   weight_upper_bound=30, tchla_weight=1, weight_prior_n=5, method="varpro",
                   seed=1, total_includes_dv=True, prior_sd=None):
    """Port of the R function ``compare_models()``.

    ``models`` maps a model name to the list of classes (rows of ``Fmat``) it
    contains. All models share one residual variance per cluster, from the
    unpenalised fit of the full class set; the ratios are integrated by Laplace's
    method and each profiled abundance is charged half the log of the number of
    pigments (BIC). The comparison is approximate: in synthetic tests it kept
    every class that was present but kept an absent class in three of five
    datasets, with overconfident probabilities.

    Returns a DataFrame (best first) with classes, ratios, log_evidence, delta,
    probability and RMSE; the fits are in ``.attrs["fits"]``.
    """
    if not isinstance(models, dict) or not models:
        raise ValueError("models must be a non-empty dict of class-name lists.")
    prep = sa_new_prepare(S, Fmat, do_matrix_checks, clusters)
    unknown = sorted(set(c for v in models.values() for c in v) - set(prep["Fmat"].index))
    if unknown:
        raise ValueError("Classes not in Fmat (after matrix checks): " + ", ".join(unknown))
    if weighting == "bounded":
        weights = sa_new_weights(prep, weight_upper_bound, tchla_weight)
    elif weighting == "estimate":
        weights = estimate_weights(prep, user_defined_min_max, prior_centre, method,
                                   weight_upper_bound, weight_prior_n, seed, total_includes_dv,
                                   prior_sd=prior_sd)
    else:
        raise ValueError("weighting must be 'bounded' or 'estimate'.")
    full = fit_pigments_prior(prep["S_norm"], prep["Fmat"], user_defined_min_max,
                              clusters=prep["clusters"], prior_centre=prior_centre, prior_sd=prior_sd,
                              do_matrix_checks=False, method=method, weights=weights,
                              anneal=False, seed=seed, total_includes_dv=total_includes_dv)
    sigma2 = full["sigma2"].to_numpy()
    p = prep["S_norm"].shape[1]
    n = len(prep["S_norm"])
    rows, fits = [], {}
    for name, classes in models.items():
        classes = list(dict.fromkeys(classes))
        Fsub = prep["Fmat"].loc[classes]
        centre = None if prior_centre is None else pd.DataFrame(prior_centre).loc[classes]
        fit = fit_pigments_prior(prep["S_norm"], Fsub, user_defined_min_max,
                                 clusters=prep["clusters"], prior_centre=centre, prior_sd=prior_sd,
                                 do_matrix_checks=False, method=method, weights=weights,
                                 anneal=anneal, niter=niter, seed=seed,
                                 total_includes_dv=total_includes_dv, sigma2=sigma2)
        fits[name] = fit
        evidence = fit["score"] - 0.5 * n * len(classes) * np.log(p)
        rows.append(dict(model=name, classes=len(classes),
                         ratios=int((fit["prior"]["sd_log"].to_numpy() > 0).sum()),
                         log_evidence=evidence, RMSE=fit["RMSE"]))
    out = pd.DataFrame(rows)
    out["delta"] = out["log_evidence"] - out["log_evidence"].max()
    out["probability"] = np.exp(out["delta"]) / np.exp(out["delta"]).sum()
    out = out[["model", "classes", "ratios", "log_evidence", "delta", "probability", "RMSE"]]
    out = out.sort_values("log_evidence", ascending=False).reset_index(drop=True)
    out.attrs["fits"] = fits
    return out


def screen_absent_groups(prep, weights, user_defined_min_max, prior_centre, method, seed,
                         total_includes_dv, threshold, min_evidence, protect=(), prior_sd=None):
    """Test small classes for support (port of the R internal).

    Classes whose mean share of Tchla in a quick fit is below ``threshold``
    are tested in turn, smallest first, as if earlier flagged classes were
    removed; a class is flagged when the model without it has at least
    ``min_evidence`` more log evidence (as in ``compare_models()``). Returns
    the classes that would be kept and a table of tests.
    """
    S = prep["S_norm"]
    p, n = S.shape[1], len(S)
    penalty = 0.5 * n * np.log(p)

    def fit_classes(classes, sigma2=None):
        centre = None if prior_centre is None else pd.DataFrame(prior_centre).loc[classes]
        return fit_pigments_prior(S, prep["Fmat"].loc[classes], user_defined_min_max,
                                  clusters=prep["clusters"], prior_centre=centre, prior_sd=prior_sd,
                                  do_matrix_checks=False, method=method, weights=weights,
                                  anneal=False, seed=seed, total_includes_dv=total_includes_dv,
                                  sigma2=sigma2, widen_bounds=False)

    classes = list(prep["Fmat"].index)
    full = fit_classes(classes)
    C = full["Class abundances"].to_numpy(dtype=float)
    share = pd.Series((C / np.maximum(C.sum(axis=1, keepdims=True), np.finfo(float).eps)).mean(axis=0),
                      index=full["Class abundances"].columns)
    protect = dict(protect) if isinstance(protect, dict) else {c: "kept" for c in protect}
    small = [c for c in share.sort_values(kind="stable").index if share[c] < threshold]
    kept = [c for c in small if c in protect]
    candidates = [c for c in small if c not in protect]
    order = kept + candidates
    table = pd.DataFrame({"class": order, "mean_share": [100 * share[c] for c in order],
                          "delta_log_evidence": [np.nan] * len(order), "delta_fit": [np.nan] * len(order),
                          "delta_penalty": [np.nan] * len(order), "favours_removal": [False] * len(order),
                          "removed": [False] * len(order),
                          "note": [protect[c] for c in kept] + ["tested"] * len(candidates)})
    if not candidates or len(classes) < 2:
        return classes, table
    sigma2 = full["sigma2"].to_numpy()
    current = classes
    current_fit = fit_classes(current, sigma2)
    if not np.isfinite(current_fit["score"]):
        table.loc[table["class"].isin(candidates), "note"] = "not tested: no evidence (every ratio fixed)"
        return classes, table
    for c in candidates:
        i = order.index(c)
        trial = [x for x in current if x != c]
        if not trial:
            continue
        trial_fit = fit_classes(trial, sigma2)
        if not np.isfinite(trial_fit["score"]):
            table.loc[i, "note"] = "not tested: no evidence (every ratio fixed)"
            continue
        d_fit = trial_fit["score"] - current_fit["score"]
        table.loc[i, ["delta_fit", "delta_penalty", "delta_log_evidence"]] = [d_fit, penalty, d_fit + penalty]
        if d_fit + penalty >= min_evidence:
            table.loc[i, "favours_removal"] = True
            current, current_fit = trial, trial_fit
    return current, table


def detected_unique_markers(S, Fmat, detection_limit=0.0, rare_fraction=0.1):
    """Classes with a marker pigment of their own (no other class in Fmat has
    it) above the detection limit in at least one sample, mapped to the reason;
    and, for classes whose own markers are all detected in fewer than
    ``rare_fraction`` of samples, (pigment seen most often, number of samples)."""
    hits = {}
    for p in Fmat.columns:
        if p.lower() == "tchla" or p not in S.columns:
            continue
        owners = list(Fmat.index[Fmat[p] > 0])
        if len(owners) != 1:
            continue
        dl = detection_limit.get(p, 0.0) if isinstance(detection_limit, dict) else float(detection_limit)
        x = pd.to_numeric(S[p], errors="coerce").to_numpy(dtype=float)
        n_det = int(np.sum(np.isfinite(x) & (x > dl)))
        if n_det:
            hits.setdefault(owners[0], []).append((p, n_det))
    N = len(S)
    out, rare = {}, {}
    for g, h in hits.items():
        is_rare = [n < rare_fraction * N for _, n in h]
        out[g] = "; ".join(f"kept: {p} detected in {n} of {N} samples" + (" (rare)" if r else "")
                           for (p, n), r in zip(h, is_rare))
        if all(is_rare):
            rare[g] = max(h, key=lambda t: t[1])
    return out, rare
