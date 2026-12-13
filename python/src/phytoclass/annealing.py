"""simulated_annealing_new() and its figures."""
import warnings

import numpy as np
import pandas as pd

from .checks import DV_NAMES, load_Fm, load_Fp, matrix_checks, numeric_columns
from .fit import _class_group_index, fit_pigments_prior
from .identifiability import _identifiability_warning, trade_limits

PALETTE_11 = ["#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
              "#D55E00", "#CC79A7", "#009E73", "#001E73", "#013E73"]
PALETTE_15 = ["#004949", "#009292", "#FF6DB6", "#FFB6DB", "#490092", "#006DDB",
              "#B66DFF", "#6DB6FF", "#B6DBFF", "#920000", "#924900", "#DB6D00",
              "#24FF24", "#FFFF6D", "#999999"]


def simulated_annealing_new(S, Fmat=None, user_defined_min_max=None, do_matrix_checks=True,
                            clusters=None, prior_centre=None, anneal=True, niter=100,
                            weight_upper_bound=30, tchla_weight=1, weighting="bounded",
                            weight_prior_n=5, method="varpro", uncertainty=False, ndraws=1000,
                            level=0.6827, uncertainty_method="laplace", abundance_noise=True,
                            hyper_draws=200, widen_bounds=True, max_widen=2, widen_factor=2.0, widen_threshold=2.0, widen_sole_markers=False, anneal_subsample=300,
                            verbose=True, seed=1, total_includes_dv=True, plot=True,
                            curvature="gauss_newton", class_groups=None,
                            identifiability_threshold=10.0, correlation=True, prior_sd=None,
                            test_absent="warn", absent_threshold=0.02, absent_evidence=10.0,
                            detection_limit=0.0, rare_marker="keep", rare_marker_fraction=0.1,
                            pigment_sd=None):
    """Drop-in alternative to phytoclass simulated_annealing().

    Port of the R function ``simulated_annealing_new()``. Samples are normalised
    to unit row sum and weighted with the Bounded_weights formula, with Tchla
    weighted by ``tchla_weight`` (default 1, ``weighting="bounded"``), or with weights
    estimated from the residuals (``weighting="estimate"``); ratios are fitted by
    variable projection with a data-calibrated prior; class abundances are
    scaled to each sample's Tchla, and a DV chl a carrier (Prochlorococcus) is
    set to the measured DV chl a.

    ``RMSE`` is computed as in the R ``simulated_annealing()``: unweighted on the
    row-normalised data, so it is dominated by Tchla. The original method
    searches the ratios to minimise that RMSE, whereas this one minimises the
    weighted error (``Weighted RMSE``), in which every pigment counts, so it can
    report a slightly higher ``RMSE`` while fitting the marker pigments far
    better. In synthetic tests the original gave the lower RMSE on 8 of 8
    datasets but the larger error in class fractions on 7 of 8.

    Returns a dict with ``F matrix``, ``RMSE``, ``Weighted RMSE``, ``condition number``,
    ``Class abundances``, ``Figure``, ``MAE``, ``Error``, ``F interval``,
    ``prior``, ``score``, ``trace``, ``weights``, ``bounds`` (ratio bounds used,
    with any widening), ``F_mat_iter`` and ``converge_plot`` (pigment ratios
    through the annealing, as in the original R function), ``prior_plot`` (when
    annealing ran) and, with ``uncertainty=True``, ``Class abundances lower``,
    ``Class abundances upper``, ``Class abundances sd`` and ``uncertainty``.
    By default (``level=0.6827``) lower and upper span one standard deviation
    either side; use ``level=0.95`` for 95% intervals.

    Also returned: ``precision`` (posterior precision diagnostics) and
    ``identifiability`` (the ``pairs`` table of ``trade_limits()``), with a
    warning when the feasible range of a transfer between two classes with an
    identical fit spans a median of at least ``identifiability_threshold``
    percent of Tchla in any cluster.
    ``class_groups`` (a dict of class names) adds ``Group abundances`` and,
    with ``uncertainty=True``, their lower, upper and sd computed within each
    draw.

    ``pigment_sd`` propagates known measurement uncertainty into the
    uncertainty draws: one number (relative, e.g. 0.05), a dict by pigment
    (relative; others exact), or an array/DataFrame shaped like ``S``
    (absolute, in its units). ``uncertainty["noise"]`` reports the residual,
    measurement and model-error variances. Needs ``uncertainty=True``.

    ``test_absent`` tests classes averaging under ``absent_threshold`` of Tchla
    in a quick fit, in turn, with the evidence of ``compare_models()``; a class
    is flagged when the model without it has at least ``absent_evidence`` more
    log evidence. ``absent_test`` splits each test into the change in fit and
    the complexity penalty. ``"warn"`` (default) keeps flagged classes with a
    warning; ``"remove"`` removes them (abundance 0, lower/upper/sd NaN);
    ``"off"`` skips the test (True/False are read as "remove"/"off"). A class
    is never flagged when a marker pigment of its own (no other class in
    ``Fmat`` has it, e.g. peridinin, alloxanthin) is above ``detection_limit``
    (a number, or a dict by pigment; default 0) in at
    least one sample, or when it carries DV chl a. A small class kept only
    because its own markers are seen in fewer than ``rare_marker_fraction``
    (10%) of samples triggers a warning; ``rare_marker="test"`` lets the
    evidence test decide instead.
    ``test_absent=False`` keeps every class.
    """
    if weighting not in ("bounded", "estimate"):
        raise ValueError("weighting must be 'bounded' or 'estimate'.")
    if not np.isfinite(tchla_weight) or tchla_weight <= 0:
        raise ValueError("tchla_weight must be a positive number.")
    prep = sa_new_prepare(S, Fmat, do_matrix_checks, clusters, detection_limit)
    if weighting == "bounded":
        weights = sa_new_weights(prep, weight_upper_bound, tchla_weight)
    else:
        weights = estimate_weights(prep, user_defined_min_max, prior_centre, method,
                                   weight_upper_bound, weight_prior_n, seed, total_includes_dv,
                                   prior_sd=prior_sd)
    absent = None
    all_classes = list(prep["Fmat"].index)
    if test_absent is True:
        test_absent = "remove"
    if test_absent is False or test_absent is None:
        test_absent = "off"
    if test_absent not in ("warn", "remove", "off"):
        raise ValueError("test_absent must be 'warn', 'remove' or 'off'.")
    if test_absent != "off" and len(all_classes) > 1:
        from .compare import detected_unique_markers, screen_absent_groups
        dv_cols = [c for c in prep["Fmat"].columns if c.lower() in DV_NAMES]
        if rare_marker not in ("keep", "test"):
            raise ValueError("rare_marker must be 'keep' or 'test'.")
        protect, rare = detected_unique_markers(prep["S"], prep["Fmat"], detection_limit, rare_marker_fraction)
        if rare_marker == "test":
            protect = {g: v for g, v in protect.items() if g not in rare}
        for g in (list(prep["Fmat"].index[prep["Fmat"][dv_cols[0]] > 0]) if dv_cols else []):
            protect.setdefault(g, "kept: carries DV chl a")
        keep, absent = screen_absent_groups(prep, weights, user_defined_min_max, prior_centre, method,
                                            seed, total_includes_dv, absent_threshold, absent_evidence,
                                            protect, prior_sd=prior_sd)
        rare = {g: v for g, v in rare.items() if g in set(absent["class"])}
        if rare:
            N = len(prep["S"])
            parts = []
            for g, (pig, n) in rare.items():
                i = absent.index[absent["class"] == g][0]
                if rare_marker == "test":
                    absent.loc[i, "note"] = f"tested: {pig} detected in {n} of {N} samples (rare)"
                    fate = (("removed by the evidence test" if test_absent == "remove" else
                             "flagged by the evidence test (kept with test_absent='warn')")
                            if absent.loc[i, "favours_removal"] else "kept by the evidence test")
                else:
                    fate = "kept for the whole dataset"
                parts.append(f"{pig} was detected in only {n} of {N} samples ({100 * n / N:.0f}%), so {g} was {fate}")
            warnings.warn("; ".join(parts) + ". If the group is not there, remove it from Fmat or raise "
                          "detection_limit for that pigment; rare_marker='test' lets the evidence test decide; "
                          "if it is there in those samples only, consider fitting them as a separate cluster.",
                          stacklevel=2)
        flagged = absent[absent["favours_removal"].astype(bool).to_numpy()]

        def describe(t):
            return ", ".join(f"{c} ({sh:.1f}% of Tchla; evidence for removal {d:+.1f} = fit {fi:+.1f}, "
                             f"complexity penalty {pe:+.1f})"
                             for c, sh, d, fi, pe in zip(t["class"], t["mean_share"], t["delta_log_evidence"],
                                                         t["delta_fit"], t["delta_penalty"]))
        if len(flagged) and test_absent == "warn":
            warnings.warn("The pigments do not support these small group(s): " + describe(flagged)
                          + ". They may be absent, or below what the inversion can resolve; their abundances are "
                          "reported but are not reliable. test_absent='remove' removes them; test_absent='off' "
                          "skips the test.", stacklevel=2)
        removed = list(flagged["class"]) if test_absent == "remove" else []
        absent["removed"] = absent["class"].isin(removed)
        if removed:
            prep = dict(prep, Fmat=prep["Fmat"].loc[keep])
            if prior_centre is not None and hasattr(prior_centre, "index"):
                prior_centre = pd.DataFrame(prior_centre).loc[keep]
            if prior_sd is not None and hasattr(prior_sd, "index"):
                prior_sd = pd.DataFrame(prior_sd).loc[keep]
            if class_groups:
                class_groups = {g: [c for c in ([m] if isinstance(m, str) else m) if c not in removed]
                                for g, m in class_groups.items()}
                class_groups = {g: m for g, m in class_groups.items() if m} or None
            print("Removed group(s) the pigments do not support (absent, or too small to resolve): "
                  + describe(flagged) + ". Their abundances are 0 and their uncertainty NA. "
                  "test_absent='warn' keeps them.")

    def pad(df, fill=0.0):
        df = pd.DataFrame(df).copy()
        for c in all_classes:
            if c not in df.columns:
                df[c] = fill
        return df[[c for c in all_classes if c in df.columns] + [c for c in df.columns if c not in all_classes]]
    noise_sd = abs_sd = None
    if pigment_sd is not None:
        if not uncertainty or not abundance_noise:
            warnings.warn("pigment_sd is used only with uncertainty=True and abundance_noise=True.", stacklevel=2)
        abs_sd = pigment_sd_matrix(pigment_sd, prep["S"])
        noise_sd = abs_sd / prep["S"].to_numpy(dtype=float).sum(axis=1, keepdims=True)
    rescale = _rescaler(prep, total_includes_dv, abs_sd)
    fit = fit_pigments_prior(prep["S_norm"], prep["Fmat"], user_defined_min_max,
                             clusters=prep["clusters"], prior_centre=prior_centre,
                             do_matrix_checks=False, method=method, weights=weights,
                             anneal=anneal, niter=niter, seed=seed, verbose=verbose,
                             total_includes_dv=total_includes_dv, uncertainty=uncertainty,
                             ndraws=ndraws, level=level, uncertainty_method=uncertainty_method,
                             abundance_noise=abundance_noise, hyper_draws=hyper_draws,
                             widen_bounds=widen_bounds, max_widen=max_widen,
                             widen_sole_markers=widen_sole_markers,
                             widen_factor=widen_factor, widen_threshold=widen_threshold,
                             anneal_subsample=anneal_subsample, curvature=curvature,
                             class_groups=class_groups, correlation=correlation,
                             prior_sd=prior_sd, noise_sd=noise_sd,
                             _transform=rescale)
    S_norm, clusters = prep["S_norm"], prep["clusters"]
    F_per = fit["F matrix"] if isinstance(fit["F matrix"], dict) else {None: fit["F matrix"]}
    labels = list(dict.fromkeys(clusters.tolist()))
    condition = {}
    for label, F in zip(labels, F_per.values()):
        rows = clusters == label
        condition[label] = float(np.linalg.cond(F.to_numpy() @ S_norm.to_numpy()[rows].T))
    if verbose:
        print("\nCondition number = " + ", ".join(str(round(v)) for v in condition.values()))
    C = rescale(fit["Class abundances"].to_numpy(), np.arange(len(S_norm)))
    abundances = pad(pd.DataFrame(C, index=prep["S"].index, columns=fit["Class abundances"].columns))
    error = fit["Error"]
    out = {
        "F matrix": fit["F matrix"],
        "RMSE": float(np.sqrt(np.mean(error.to_numpy() ** 2))),
        "Weighted RMSE": float(np.sqrt(np.mean(
            (error.to_numpy() * pd.Series(weights, index=prep["S"].columns)[error.columns].to_numpy()) ** 2))),
        "condition number": next(iter(condition.values())) if len(condition) == 1 else condition,
        "Class abundances": abundances,
        "Figure": phyto_figure(abundances) if plot else None,
        "MAE": error.abs().mean(axis=0),
        "Error": error,
        "F interval": fit["F interval"],
        "prior": fit["prior"],
        "score": fit["score"],
        "trace": fit["trace"],
        "weights": pd.Series(weights, index=prep["S"].columns),
        "bounds": fit["bounds"],
        "precision": fit["precision"],
    }
    if absent is not None:
        out["absent_test"] = absent
    if len(labels) > 1:
        out["clusters"] = clusters
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        groups_idx = _class_group_index(class_groups, list(abundances.columns))
    if groups_idx:
        out["Group abundances"] = pd.DataFrame(
            {g: abundances.iloc[:, idx].sum(axis=1) for g, idx in groups_idx.items()},
            index=abundances.index)
    if fit["trace"] is not None:
        path = fit["trace"].attrs.get("ratios")
        if path is not None:
            keep = np.unique(np.round(np.linspace(0, len(path) - 1, min(len(path), 101))).astype(int))
            b = fit["bounds"]
            out["F_mat_iter"] = pd.DataFrame({
                "iter": np.repeat(keep, len(b)), "phyto": np.tile(b["class"].to_numpy(), len(keep)),
                "pigment": np.tile(b["pigment"].to_numpy(), len(keep)), "ratio": path[keep].ravel()})
            if plot:
                out["converge_plot"] = convergence_figure(out["F_mat_iter"])
        if plot:
            out["prior_plot"] = prior_trace_figure(fit["trace"])
    if uncertainty:
        unc = fit["uncertainty"]
        out["Class abundances lower"] = pad(unc["lower"].set_axis(prep["S"].index), np.nan)
        out["Class abundances upper"] = pad(unc["upper"].set_axis(prep["S"].index), np.nan)
        out["Class abundances sd"] = pad(unc["sd"].set_axis(prep["S"].index), np.nan)
        if unc.get("groups") is not None:
            for key in ("lower", "upper", "sd"):
                out[f"Group abundances {key}"] = unc["groups"][key].set_axis(prep["S"].index)
        out["uncertainty"] = unc
    out["identifiability"] = trade_limits(out)["pairs"]
    _identifiability_warning(out["identifiability"], identifiability_threshold)
    return out


def sa_new_prepare(S, Fmat, do_matrix_checks, clusters, detection_limit=0.0):
    """Data preparation shared with compare_models(), as in simulated_annealing()."""
    S = numeric_columns(S).copy()
    if clusters is None:
        clusters = np.ones(len(S), dtype=int)
    clusters = np.asarray(clusters)
    if clusters.shape != (len(S),) or pd.isna(clusters).any():
        raise ValueError("clusters needs one non-missing label per row of S.")
    dv = [c for c in S.columns if c.lower() in DV_NAMES]
    if Fmat is None:
        Fmat = load_Fp() if dv else load_Fm()
    Fmat = pd.DataFrame(Fmat)
    if len(dv) == 1:
        fdv = [c for c in Fmat.columns if c.lower() in DV_NAMES]
        if fdv:
            S = S.rename(columns={dv[0]: fdv[0]})
    if do_matrix_checks:
        # Marker pigments of a single class detected in any sample are never
        # dropped by the 1% rule of matrix_checks().
        Fpos = pd.DataFrame(Fmat)[[c for c in pd.DataFrame(Fmat).columns if c in S.columns]] > 0
        own = [c for c in Fpos.columns if Fpos[c].sum() == 1 and c.lower() != "tchla"]
        dl = (lambda c: detection_limit.get(c, 0.0)) if isinstance(detection_limit, dict) else (lambda c: float(detection_limit))
        keep_pigments = [c for c in own if np.any(pd.to_numeric(S[c], errors="coerce").to_numpy(dtype=float) > dl(c))]
        S, Fmat = matrix_checks(S, Fmat, keep_pigments=keep_pigments)
    S = S[list(Fmat.columns)]
    low = [c.lower() for c in S.columns]
    reference = low.index("tchla") if "tchla" in low else S.shape[1] - 1
    totals = S.sum(axis=1).to_numpy(dtype=float)
    if np.any(totals <= 0):
        raise ValueError("Every sample needs at least one nonzero pigment.")
    return dict(S=S, Fmat=Fmat, S_norm=S.div(totals, axis=0),
                S_chl=S.iloc[:, reference].to_numpy(dtype=float), reference=reference,
                clusters=clusters)


def sa_new_weights(prep, cap, tchla_weight):
    with np.errstate(divide="ignore"):
        w = np.minimum(1 / prep["S_norm"].mean(axis=0).to_numpy(), cap)
    w[prep["reference"]] = tchla_weight
    return w


def estimate_weights(prep, user_defined_min_max, prior_centre, method, cap, nu, seed,
                     total_includes_dv, maxit=20, prior_sd=None):
    """w_j = 1 / sigma_j from the residuals, shrunk towards the inverse-mean shape."""
    if not np.isfinite(nu) or nu <= 0:
        raise ValueError("weight_prior_n must be a positive number.")
    with np.errstate(divide="ignore"):
        w0 = np.minimum(1 / prep["S_norm"].mean(axis=0).to_numpy(), cap)
    w = w0.copy()
    change = np.inf
    for _ in range(maxit):
        fit = fit_pigments_prior(prep["S_norm"], prep["Fmat"], user_defined_min_max,
                                 clusters=prep["clusters"], prior_centre=prior_centre,
                                 do_matrix_checks=False, method=method, weights=w, anneal=False,
                                 seed=seed, total_includes_dv=total_includes_dv, prior_sd=prior_sd)
        E = fit["Error"].to_numpy()
        kappa2 = np.mean((E * w0) ** 2)
        sigma2 = (np.sum(E ** 2, axis=0) + nu * kappa2 / w0 ** 2) / (len(E) + nu)
        w_new = 1 / np.sqrt(sigma2)
        w_new *= np.exp(np.mean(np.log(w0)) - np.mean(np.log(w_new)))
        change = np.max(np.abs(np.log(w_new / w)))
        w = w_new
        if change < 0.01:
            break
    if change >= 0.01:
        warnings.warn(f"Weight estimation did not converge in {maxit} iterations.")
    return w


def _rescaler(prep, total_includes_dv, abs_sd=None):
    """Scale class Chl a to measured chlorophyll; a class carrying DV chl a is set
    to the measured DV chl a. In an uncertainty draw, z holds that draw's standard
    normal measurement errors (samples by pigments), so Tchla and DV chl a are
    perturbed by the same errors used in the draw's fit (needs abs_sd)."""
    S, S_chl, Fmat = prep["S"], prep["S_chl"], prep["Fmat"]
    ref = prep["reference"]
    dv_cols = [i for i, c in enumerate(S.columns) if c.lower() in DV_NAMES]
    dv_class = np.flatnonzero(Fmat.iloc[:, dv_cols[0]].to_numpy() > 0) if len(dv_cols) == 1 else []
    dv_values = S.iloc[:, dv_cols[0]].to_numpy(dtype=float) if len(dv_cols) == 1 else None

    def rescale(C, rows, z=None):
        C = np.array(C, dtype=float, copy=True)
        chl = np.asarray(S_chl[rows], dtype=float)
        if z is not None:
            chl = np.maximum(chl + abs_sd[rows, ref] * z[:, ref], 0)
        if len(dv_class):
            dv = dv_values[rows]
            if z is not None:
                dv = np.maximum(dv + abs_sd[rows, dv_cols[0]] * z[:, dv_cols[0]], 0)
            target = np.maximum(chl - dv, 0) if total_includes_dv else chl
            others = np.setdiff1d(np.arange(C.shape[1]), dv_class)
            total = C[:, others].sum(axis=1)
            total[total == 0] = 1
            C[:, others] = C[:, others] / total[:, None] * target[:, None]
            C[:, dv_class] = (dv / len(dv_class))[:, None]
            return C
        total = C.sum(axis=1)
        total[total == 0] = 1
        return C / total[:, None] * chl[:, None]
    return rescale


def phyto_figure(c_matrix):
    """Stacked area plot of class abundances per sample (matplotlib Figure)."""
    import matplotlib.pyplot as plt

    k = c_matrix.shape[1]
    colours = PALETTE_11 if k <= 11 else PALETTE_15 if k <= 15 else None
    order = sorted(c_matrix.columns)  # ggplot orders the legend alphabetically
    fig, ax = plt.subplots(figsize=(8, 4.5))
    x = np.arange(1, len(c_matrix) + 1)
    ax.stackplot(x, *[c_matrix[c].to_numpy() for c in order], labels=order,
                 colors=colours[:k] if colours else None)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(0, c_matrix.sum(axis=1).max() * 1.2)
    ax.set_xlabel("Sample number")
    ax.set_ylabel(r"Chl a concentrations (mg m$^{-3}$)")
    ax.legend(title="Phytoplankton\nNames", bbox_to_anchor=(1.02, 1), loc="upper left",
              frameon=False)
    fig.tight_layout()
    plt.close(fig)
    return fig


def convergence_figure(fm_iter):
    """Pigment ratios through the annealing, one panel per class (as in R)."""
    import matplotlib.pyplot as plt

    classes = list(dict.fromkeys(fm_iter["phyto"]))
    pigments = list(dict.fromkeys(fm_iter["pigment"]))
    colours = dict(zip(pigments, plt.cm.tab20(np.linspace(0, 1, max(len(pigments), 2)))))
    ncol = 3
    nrow = int(np.ceil(len(classes) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(11, 2.6 * nrow), sharex=True, sharey=True,
                             squeeze=False)
    for ax, cl in zip(axes.ravel(), classes):
        d = fm_iter[fm_iter["phyto"] == cl]
        for pg, g in d.groupby("pigment", sort=False):
            ax.plot(g["iter"], g["ratio"], marker="o", ms=2, lw=1, color=colours[pg], label=pg)
        ax.set_title(cl, fontsize=9)
        ax.set_ylim(bottom=0)
    for ax in axes.ravel()[len(classes):]:
        ax.axis("off")
    handles = [plt.Line2D([], [], color=colours[p], marker="o", lw=1) for p in pigments]
    fig.legend(handles, pigments, title="Pigment", loc="center right", frameon=False)
    fig.supxlabel("Iteration Number")
    fig.supylabel("Pigment Ratio")
    fig.tight_layout(rect=(0, 0, 0.88, 1))
    plt.close(fig)
    return fig


def prior_trace_figure(trace):
    """Annealing score per iteration (matplotlib Figure)."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(trace["iter"], trace["score"], color="#999999", label="Current")
    ax.plot(trace["iter"], trace["best"], color="#0072B2", label="Best")
    ax.set_xlabel("Iteration Number")
    ax.set_ylabel("Log marginal likelihood")
    ax.legend(frameon=False)
    fig.tight_layout()
    plt.close(fig)
    return fig


def pigment_sd_matrix(pigment_sd, S):
    """Absolute sd of every measurement: a number or dict (relative) or an
    array/DataFrame shaped like S (absolute)."""
    Sv = S.to_numpy(dtype=float)
    if isinstance(pigment_sd, pd.DataFrame):
        missing = [c for c in S.columns if c not in pigment_sd.columns]
        if missing:
            raise ValueError("pigment_sd lacks pigments: " + ", ".join(missing))
        A = pigment_sd[list(S.columns)].to_numpy(dtype=float)
    elif isinstance(pigment_sd, dict):
        unknown = [c for c in pigment_sd if c not in S.columns]
        if unknown:
            warnings.warn("pigment_sd: not in the data and ignored: " + ", ".join(unknown), stacklevel=3)
        rel = np.array([float(pigment_sd.get(c, 0.0)) for c in S.columns])
        A = np.abs(Sv) * rel
    elif np.ndim(pigment_sd) == 0:
        A = np.abs(Sv) * float(pigment_sd)
    else:
        A = np.asarray(pigment_sd, dtype=float)
    if A.shape != Sv.shape:
        raise ValueError("pigment_sd must have one row per sample and one column per pigment.")
    if not np.all(np.isfinite(A)) or np.any(A < 0):
        raise ValueError("pigment_sd must be finite and non-negative.")
    return A
