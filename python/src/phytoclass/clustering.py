"""cluster_markers(): cluster samples by the ratios between a group's own marker
pigments, keeping a split only if it predicts held-out samples better."""
import warnings

import numpy as np
import pandas as pd
from scipy.cluster.vq import kmeans2

from .annealing import sa_new_prepare, sa_new_weights
from .engine import Problem
from .fit import fit_pigments_prior


def _kmeans(Z, k, rng, nstart=20):
    """Best of nstart k-means++ runs (lowest within-cluster sum of squares)."""
    best, best_ss = None, np.inf
    for _ in range(nstart):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            centres, lab = kmeans2(Z, k, minit="++", seed=rng)
        ss = sum(((Z[lab == j] - centres[j]) ** 2).sum() for j in range(k))
        if len(np.unique(lab)) == k and ss < best_ss:
            best, best_ss = lab, ss
    return best if best is not None else np.zeros(len(Z), dtype=int)


def marker_log_ratios(S, Fmat, min_detect=0.8, detection_limit=0.0):
    """Log ratios between marker pigments that only one group has, for groups with
    at least two such markers detected in min_detect of samples (median where not
    detected). Returns (DataFrame or None, dict of markers by group)."""
    Fmat = pd.DataFrame(Fmat)
    pig = [c for c in Fmat.columns if c in S.columns and c.lower() != "tchla"]
    dl = (lambda c: detection_limit.get(c, 0.0)) if isinstance(detection_limit, dict) else (lambda c: float(detection_limit))
    X = S[pig].to_numpy(dtype=float)
    detected = {p: np.mean(np.isfinite(X[:, i]) & (X[:, i] > dl(p))) for i, p in enumerate(pig)}
    only = [p for p in pig if (Fmat[p] > 0).sum() == 1]
    feats, markers = {}, {}
    smax = np.nanmax(X) if X.size else 1.0
    for g in Fmat.index:
        own = [p for p in only if Fmat.loc[g, p] > 0 and detected[p] >= min_detect]
        if len(own) < 2:
            continue
        ref = max(own, key=lambda p: detected[p] + S[p].mean() / smax)
        markers[g] = own
        for p in own:
            if p == ref:
                continue
            a, b = S[p].to_numpy(dtype=float), S[ref].to_numpy(dtype=float)
            ok = (a > dl(p)) & (b > dl(ref))
            x = np.full(len(S), np.nan)
            x[ok] = np.log(a[ok] / b[ok])
            x[~ok] = np.median(x[ok])
            feats[f"{p}/{ref}"] = x
    if not feats:
        return None, markers
    return pd.DataFrame(feats, index=S.index), markers


def cluster_markers(S, Fmat=None, kmax=3, min_n=25, folds=5, block=None, min_detect=0.8,
                    detection_limit=0.0, min_se=2.0, do_matrix_checks=True,
                    weight_upper_bound=30, tchla_weight=1.0, seed=1, verbose=True):
    """Port of the R function ``cluster_markers()``: k-means on log ratios between a
    group's own marker pigments, a split kept only if its ratio matrices predict
    held-out samples (assigned by nearest centre) better than one matrix by more
    than ``min_se`` standard errors. One cluster is the default outcome.

    Returns a dict with ``labels`` (for ``clusters=`` of ``simulated_annealing``),
    ``k``, ``test`` (DataFrame), ``features`` and ``markers``."""
    prep = sa_new_prepare(S, Fmat, do_matrix_checks, None, detection_limit)
    Sdf, Fdf = prep["S"], pd.DataFrame(prep["Fmat"])
    n = len(Sdf)
    say = print if verbose else (lambda *a, **k: None)

    def one(msg, markers=None, features=None, test=None):
        if msg:
            say(msg)
        return dict(labels=np.ones(n, dtype=int), k=1, test=test, features=features, markers=markers or {})

    X, markers = marker_log_ratios(Sdf, Fdf, min_detect, detection_limit)
    if X is None:
        return one("No group has two marker pigments of its own detected in at least "
                   f"{round(100 * min_detect)}% of samples; one cluster.")
    if n < 2 * min_n:
        return one("Too few samples for two clusters of min_n; one cluster.", markers, X)
    w = sa_new_weights(prep, weight_upper_bound, tchla_weight)
    block = np.arange(n) if block is None else np.asarray(block)
    if len(block) != n:
        raise ValueError("block needs one value per row of S.")
    ub, inv = np.unique(block, return_inverse=True)
    folds = min(int(folds), len(ub))
    if folds < 2:
        raise ValueError("Need at least two blocks for cross-validation.")
    rng = np.random.default_rng(seed)
    fold = rng.permutation(np.resize(np.arange(folds), len(ub)))[inv]
    kmax = max(1, min(int(kmax), n // min_n))
    Xv = X.to_numpy()
    s_norm = prep["S_norm"].to_numpy(dtype=float)
    loss = np.full((n, kmax), np.nan)
    failed = np.zeros(kmax, dtype=bool)
    for f in range(folds):
        tr, te = fold != f, fold == f
        mu = Xv[tr].mean(axis=0)
        sd = Xv[tr].std(axis=0, ddof=1)
        sd[~np.isfinite(sd) | (sd == 0)] = 1
        Z = (Xv - mu) / sd
        problem = Problem(s_norm[te], w)
        for k in range(1, kmax + 1):
            if failed[k - 1]:
                continue
            if k == 1:
                lab = np.zeros(tr.sum(), dtype=int)
            else:
                lab = _kmeans(Z[tr], k, rng)
                if np.bincount(lab, minlength=k).min() < min_n * (folds - 1) / folds:
                    failed[k - 1] = True
                    continue
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fit = fit_pigments_prior(prep["S_norm"][tr], Fdf, None, clusters=lab, do_matrix_checks=False,
                                         weights=w, anneal=False, widen_bounds=False)
            Fl = fit["F matrix"]
            Fl = list(Fl.values()) if isinstance(Fl, dict) else [Fl]
            labs = list(dict.fromkeys(lab.tolist()))
            if k == 1:
                a = np.zeros(te.sum(), dtype=int)
            else:
                centres = np.stack([Z[tr][lab == l].mean(axis=0) for l in labs])
                a = np.argmin(((Z[te][:, None, :] - centres[None]) ** 2).sum(axis=2), axis=1)
            L = np.empty((te.sum(), len(Fl)))
            for i, F in enumerate(Fl):
                F = np.asarray(F, dtype=float)
                _, _, C = problem.evaluate(F, collect=True)
                L[:, i] = ((((s_norm[te] - C @ F) * w)) ** 2).sum(axis=1)
            loss[te, k - 1] = L[np.arange(te.sum()), a]
    loss[:, failed] = np.nan
    total = loss.sum(axis=0)
    gain = total[0] - total
    se = np.array([np.nan if k == 0 or failed[k] else np.std(loss[:, 0] - loss[:, k], ddof=1) * np.sqrt(n)
                   for k in range(kmax)])
    ok = [k for k in range(1, kmax) if np.isfinite(gain[k]) and np.isfinite(se[k]) and gain[k] > min_se * se[k]]
    k = (max(ok, key=lambda j: gain[j]) + 1) if ok else 1
    labels = np.ones(n, dtype=int)
    if k > 1:
        lab = _kmeans(((Xv - Xv.mean(axis=0)) / Xv.std(axis=0, ddof=1)), k, np.random.default_rng(seed))
        if np.bincount(lab, minlength=k).min() >= min_n:
            labels = lab + 1
        else:
            k = 1
    test = pd.DataFrame(dict(k=np.arange(1, kmax + 1), heldout_loss=total, gain=gain, gain_se=se,
                             chosen=np.arange(1, kmax + 1) == k))
    say("One cluster: no split predicted held-out samples clearly better." if k == 1 else
        f"{k} clusters (held-out gain {gain[k - 1]:.3g}, {gain[k - 1] / se[k - 1]:.1f} standard errors).")
    return dict(labels=labels, k=k, test=test, features=X, markers=markers)
