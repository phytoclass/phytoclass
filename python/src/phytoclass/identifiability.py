"""How much abundance can move between classes without changing the fit.

Port of the R function ``trade_limits()``.
"""
import warnings

import numpy as np
import pandas as pd


def trade_limits(result, tol=1e-9):
    """Largest share of each class that can be reassigned to another class
    while every fitted pigment stays exactly the same and every ratio stays
    within the bounds used.

    With C_r' = C_r + a C_d, C_d' = (1 - a) C_d and F_d' = (F_d - a F_r) / (1 - a)
    the product CF is unchanged, so the pigments alone cannot tell the two
    solutions apart; only the prior on the ratios can. The shares are a lower
    bound on how far classes can trade off.

    Returns a dict with ``share`` (DataFrame, rows receivers and columns donors;
    a dict per cluster with clusters) and ``pairs`` (pairs that can trade:
    ``max_share``, ``median_points`` and ``max_points``, the amount that can
    move as a percentage of each sample's Tchla, and ``draw_correlation`` when
    uncertainty draws are available).
    """
    Fs = result["F matrix"]
    Fs = Fs if isinstance(Fs, dict) else {None: Fs}
    C = result["Class abundances"].to_numpy(dtype=float)
    clusters = result.get("clusters")
    clusters = np.ones(len(C), dtype=int) if clusters is None else np.asarray(clusters)
    labels = list(dict.fromkeys(clusters.tolist()))
    if len(labels) != len(Fs):
        raise ValueError(f"result has {len(Fs)} ratio matrices but {len(labels)} clusters.")
    b = result.get("bounds")
    first = next(iter(Fs.values()))
    classes = list(first.index)
    k = len(classes)
    shares = {}
    for label, Fdf in zip(labels, Fs.values()):
        F = Fdf.to_numpy(dtype=float)
        L, U = F.copy(), F.copy()
        free = np.zeros(F.shape, dtype=bool)
        if b is not None and len(b):
            for cls, pig, lo, hi in zip(b["class"], b["pigment"], b["min_used"], b["max_used"]):
                if cls in Fdf.index and pig in Fdf.columns:
                    i, j = Fdf.index.get_loc(cls), Fdf.columns.get_loc(pig)
                    L[i, j], U[i, j], free[i, j] = min(lo, F[i, j]), max(hi, F[i, j]), True
        A = np.zeros((k, k))
        for r in range(k):
            for d in range(k):
                if r != d:
                    A[r, d] = _transfer_limit(F[r], F[d], L[d], U[d], free[d], tol)
        shares[label] = pd.DataFrame(A, index=pd.Index(classes, name="receiver"),
                                     columns=pd.Index(classes, name="donor"))
    total = C.sum(axis=1)
    total = np.where(total > 0, total, np.nan)
    cluster_of = np.array([labels.index(c) for c in clusters.tolist()])
    rows = []
    for r in range(k):
        for d in range(k):
            if r == d:
                continue
            alpha = np.array([sh.iat[r, d] for sh in shares.values()])
            if np.all(alpha <= 0):
                continue
            moved = alpha[cluster_of] * C[:, d] / total * 100
            rows.append(dict(receiver=classes[r], donor=classes[d], max_share=float(alpha.max()),
                             median_points=float(np.nanmedian(moved)),
                             max_points=float(np.nanmax(moved))))
    pairs = pd.DataFrame(rows, columns=["receiver", "donor", "max_share", "median_points",
                                        "max_points"])
    if len(pairs):
        pairs = pairs.sort_values("median_points", ascending=False, kind="stable").reset_index(drop=True)
    corr = (result.get("uncertainty") or {}).get("correlation")
    if corr is not None:
        pairs["draw_correlation"] = [corr.loc[a, c] for a, c in zip(pairs["receiver"], pairs["donor"])]
    share = next(iter(shares.values())) if len(shares) == 1 else shares
    return dict(share=share, pairs=pairs)


def _transfer_limit(fr, fd, lower, upper, free, tol):
    """Largest a in [0, 1] keeping (fd - a fr) / (1 - a) within the bounds on
    free entries and unchanged on fixed entries."""
    fixed = ~free
    if np.any(fixed & (np.abs(fr - fd) > tol * np.maximum(1, np.abs(fd)))):
        return 0.0
    alpha = 1.0
    lo = free & (fr > lower)
    if lo.any():
        alpha = min(alpha, float(np.min(np.maximum(fd[lo] - lower[lo], 0) / (fr[lo] - lower[lo]))))
    hi = free & (fr < upper)
    if hi.any():
        alpha = min(alpha, float(np.min(np.maximum(upper[hi] - fd[hi], 0) / (upper[hi] - fr[hi]))))
    return max(0.0, min(alpha, 1.0))


def _identifiability_warning(pairs, threshold):
    if pairs is None or not len(pairs) or not np.isfinite(threshold):
        return
    bad = pairs[pairs["median_points"] >= threshold]
    seen, text = set(), []
    for row in bad.itertuples(index=False):
        key = frozenset((row.receiver, row.donor))
        if key in seen:
            continue
        seen.add(key)
        text.append(f"{row.donor} and {row.receiver} (up to {100 * row.max_share:.0f}% of "
                    f"{row.donor}, a median {row.median_points:.0f}% of Tchla, can be reassigned "
                    f"to {row.receiver} with an identical fit)")
    if text:
        warnings.warn("These classes cannot be separated reliably with these pigments and ratio "
                      "bounds: " + "; ".join(text) + ". Their individual abundances are set mainly "
                      "by the prior on the ratios; consider reporting their sum (class_groups) and "
                      "see trade_limits().", stacklevel=3)
