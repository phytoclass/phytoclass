"""How much abundance can move between classes without changing the fit.

Port of the R function ``trade_limits()``.
"""
import warnings

import numpy as np
import pandas as pd


def trade_limits(result, tol=1e-9):
    """Feasible range of transfers between every ordered pair of classes that
    reproduce every fitted pigment exactly.

    With C_r' = C_r + a C_d, C_d' = (1 - a) C_d and F_d' = (F_d - a F_r) / (1 - a)
    the product CF is unchanged. The range of a keeps every abundance
    non-negative and every ratio of the donor within the bounds used; positive
    a moves part of the donor to the receiver, negative a the reverse. The
    range is a lower bound on the structural ambiguity and does not depend on
    where in it the fit landed.

    Returns a dict with ``range`` (lower and upper limits of a, DataFrames with
    rows receivers and columns donors; a dict per cluster with clusters),
    ``pairs`` (``min_shift``, ``max_shift``, ``median_points`` and
    ``max_points``, the width of the range as a percentage of each sample's
    Tchla, and the median contributions of donor and receiver at both ends and
    now; with clusters ``worst_cluster`` and ``worst_cluster_points``; and
    ``draw_correlation`` when available) and ``by_cluster``.
    """
    Fs = result["F matrix"]
    Fs = Fs if isinstance(Fs, dict) else {None: Fs}
    first_F = next(iter(Fs.values()))
    C = result["Class abundances"][list(first_F.index)].to_numpy(dtype=float)
    clusters = result.get("clusters")
    clusters = np.ones(len(C), dtype=int) if clusters is None else np.asarray(clusters)
    labels = list(dict.fromkeys(clusters.tolist()))
    if len(labels) != len(Fs):
        raise ValueError(f"result has {len(Fs)} ratio matrices but {len(labels)} clusters.")
    cluster_of = np.array([labels.index(c) for c in clusters.tolist()])
    b = result.get("bounds")
    classes = list(next(iter(Fs.values())).index)
    k = len(classes)
    limits = []
    for ci, Fdf in enumerate(Fs.values()):
        F = Fdf.to_numpy(dtype=float)
        L, U = F.copy(), F.copy()
        free = np.zeros(F.shape, dtype=bool)
        if b is not None and len(b):
            for cls, pig, lo, hi in zip(b["class"], b["pigment"], b["min_used"], b["max_used"]):
                if cls in Fdf.index and pig in Fdf.columns:
                    i, j = Fdf.index.get_loc(cls), Fdf.columns.get_loc(pig)
                    L[i, j], U[i, j], free[i, j] = min(lo, F[i, j]), max(hi, F[i, j]), True
        Cc = C[cluster_of == ci]
        lower, upper = np.zeros((k, k)), np.zeros((k, k))
        for r in range(k):
            for d in range(k):
                if r != d:
                    lower[r, d], upper[r, d] = _transfer_range(F[r], F[d], L[d], U[d], free[d],
                                                               Cc[:, r], Cc[:, d], tol)
        frame = lambda a: pd.DataFrame(a, index=pd.Index(classes, name="receiver"),
                                       columns=pd.Index(classes, name="donor"))
        limits.append(dict(lower=frame(lower), upper=frame(upper)))
    total = C.sum(axis=1)
    total = np.where(total > 0, total, np.nan)
    pct = lambda x: float(np.nanmedian(x / total * 100))
    rows, by_rows = [], []
    for r in range(k):
        for d in range(k):
            if r == d:
                continue
            lo = np.array([x["lower"].iat[r, d] for x in limits])
            hi = np.array([x["upper"].iat[r, d] for x in limits])
            if np.all(hi - lo <= 0):
                continue
            a_lo, a_hi = lo[cluster_of], hi[cluster_of]
            span = (a_hi - a_lo) * C[:, d] / total * 100
            meds = [float(np.nanmedian(span[cluster_of == ci])) for ci in range(len(labels))]
            for ci, label in enumerate(labels):
                by_rows.append(dict(cluster=label, receiver=classes[r], donor=classes[d],
                                    min_shift=lo[ci], max_shift=hi[ci], median_points=meds[ci]))
            row = dict(receiver=classes[r], donor=classes[d], min_shift=float(lo.min()),
                       max_shift=float(hi.max()), median_points=float(np.nanmedian(span)),
                       max_points=float(np.nanmax(span)),
                       donor_low=pct((1 - a_hi) * C[:, d]), donor_now=pct(C[:, d]),
                       donor_high=pct((1 - a_lo) * C[:, d]),
                       receiver_low=pct(C[:, r] + a_lo * C[:, d]), receiver_now=pct(C[:, r]),
                       receiver_high=pct(C[:, r] + a_hi * C[:, d]))
            if len(labels) > 1:
                worst = int(np.nanargmax(meds))
                row.update(worst_cluster=labels[worst], worst_cluster_points=meds[worst])
            rows.append(row)
    cols = ["receiver", "donor", "min_shift", "max_shift", "median_points", "max_points"]
    pairs = pd.DataFrame(rows) if rows else pd.DataFrame(columns=cols)
    if len(pairs):
        pairs = pairs.sort_values("median_points", ascending=False, kind="stable").reset_index(drop=True)
    corr = (result.get("uncertainty") or {}).get("correlation")
    if corr is not None and len(pairs):
        pairs["draw_correlation"] = [corr.loc[a, c] for a, c in zip(pairs["receiver"], pairs["donor"])]
    rng = limits[0] if len(limits) == 1 else dict(zip(labels, limits))
    return dict(range=rng, pairs=pairs, by_cluster=pd.DataFrame(by_rows))


def _transfer_range(fr, fd, lower, upper, free, cr, cd, tol):
    """Feasible range of the transfer a for one receiver and donor."""
    if np.any(~free & (np.abs(fr - fd) > tol * np.maximum(1, np.abs(fd)))):
        return 0.0, 0.0
    present = cd > 0
    if not present.any():
        return 0.0, 0.0
    lo, hi = -float(np.min(cr[present] / cd[present])), 1.0
    gl, sl = np.maximum(fd - lower, 0), fr - lower
    gu, su = np.maximum(upper - fd, 0), upper - fr
    for j in np.flatnonzero(free):
        if sl[j] > 0:
            hi = min(hi, gl[j] / sl[j])
        elif sl[j] < 0:
            lo = max(lo, gl[j] / sl[j])
        if su[j] > 0:
            hi = min(hi, gu[j] / su[j])
        elif su[j] < 0:
            lo = max(lo, gu[j] / su[j])
    return min(lo, 0.0) + 0.0, max(hi, 0.0)


def _identifiability_warning(pairs, threshold):
    if pairs is None or not len(pairs) or not np.isfinite(threshold):
        return
    points = pairs["worst_cluster_points"] if "worst_cluster_points" in pairs else pairs["median_points"]
    bad = pairs[points >= threshold]
    seen, text = set(), []
    for row in bad.to_dict("records"):
        key = frozenset((row["receiver"], row["donor"]))
        if key in seen:
            continue
        seen.add(key)
        where = f" in cluster {row['worst_cluster']}" if "worst_cluster" in row else ""
        text.append(f"{row['donor']} and {row['receiver']}{where} ({row['donor']} could be "
                    f"{row['donor_low']:.0f}% to {row['donor_high']:.0f}% of Tchla, median, with an "
                    f"identical fit; now {row['donor_now']:.0f}%)")
    if text:
        warnings.warn("These classes cannot be separated reliably with these pigments and ratio "
                      "bounds: " + "; ".join(text) + ". Their individual abundances are set mainly "
                      "by the prior on the ratios; consider reporting their sum (class_groups) and "
                      "see trade_limits().", stacklevel=3)
