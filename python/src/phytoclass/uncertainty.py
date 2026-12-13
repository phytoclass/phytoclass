"""Posterior draws of the pigment ratios and the abundance intervals they imply.

Port of R/pigment_uncertainty.R. The ratio posterior is the Laplace
approximation at the best fit, truncated to the ratio bounds, optionally
corrected by Pareto-smoothed importance sampling (PSIS; Vehtari et al. 2024).
"""
import numpy as np


def gpd_fit(x):
    """Generalised Pareto fit of Zhang and Stephens (2009), with the adjustment of Vehtari et al."""
    x = np.sort(np.asarray(x, dtype=float))
    n = len(x)
    grid = 30 + int(np.floor(np.sqrt(n)))
    j = np.arange(1, grid + 1)
    first_quartile = x[max(0, int(np.floor(n / 4 + 0.5)) - 1)]
    theta = 1 / x[-1] + (1 - np.sqrt(grid / (j - 0.5))) / 3 / first_quartile
    k_t = np.array([np.mean(np.log1p(-t * x)) for t in theta])
    profile = n * (np.log(-theta / k_t) - k_t - 1)
    w = np.exp(profile - profile.max())
    w /= w.sum()
    theta_hat = np.sum(theta * w)
    k = np.mean(np.log1p(-theta_hat * x))
    sigma = -k / theta_hat
    return (k * n + 5) / (n + 10), sigma


def gpd_quantile(p, k, sigma):
    if abs(k) < 1e-12:
        return -sigma * np.log1p(-p)
    return sigma * np.expm1(-k * np.log1p(-p)) / k


def psis_weights(log_w):
    log_w = np.asarray(log_w, dtype=float)
    ok = np.isfinite(log_w)
    if ok.sum() < 10:
        raise RuntimeError("Too few usable posterior draws for importance sampling.")
    lw = log_w[ok] - log_w[ok].max()
    n = len(lw)
    tail_n = int(np.ceil(min(0.2 * n, 3 * np.sqrt(n))))
    order = np.argsort(lw, kind="stable")
    cutoff = lw[order[n - tail_n - 1]]
    tail = order[n - tail_n:]
    excess = np.exp(lw[tail]) - np.exp(cutoff)
    k = np.inf
    if len(np.unique(excess)) > 2 and np.all(np.isfinite(excess)):
        k, sigma = gpd_fit(excess)
        if np.isfinite(k):
            smoothed = gpd_quantile((np.arange(1, tail_n + 1) - 0.5) / tail_n, k, sigma) + np.exp(cutoff)
            lw[tail] = np.minimum(np.log(smoothed), 0)
    w = np.zeros(len(log_w))
    w[ok] = np.exp(lw)
    w /= w.sum()
    return w, float(k), float(1 / np.sum(w ** 2))


def pd_precision(post, floor):
    vals, vecs = np.linalg.eigh((post + post.T) / 2)
    return (vecs * np.maximum(vals, floor)) @ vecs.T


def ratio_draws(theta_hat, post, log_post, lo, hi, ndraws, method, floor, rng):
    m = len(theta_hat)
    post = pd_precision(post, floor)
    vals, vecs = np.linalg.eigh(post)
    root = vecs * (1 / np.sqrt(vals))  # Sigma^(1/2)
    theta, log_q, tries = np.zeros((0, m)), np.zeros(0), 0
    while len(theta) < ndraws and tries < 200:
        tries += 1
        z = rng.standard_normal((ndraws, m))
        if method == "psis":
            z = z / np.sqrt(rng.chisquare(4, ndraws) / 4)[:, None]
        cand = theta_hat + z @ root.T
        ok = np.all((cand >= lo) & (cand <= hi), axis=1)
        theta = np.vstack([theta, cand[ok]])
        log_q = np.concatenate([log_q, -(4 + m) / 2 * np.log1p(np.sum(z[ok] ** 2, axis=1) / 4)])
    if len(theta) < ndraws:
        z = rng.standard_normal((ndraws, m))
        cand = theta_hat + z @ root.T
        span = hi - lo
        u = np.mod(cand - lo, 2 * span)
        cand = lo + np.where(u > span, 2 * span - u, u)
        return cand, np.full(ndraws, 1 / ndraws), np.nan, -1.0  # ess -1 flags reflection
    theta, log_q = theta[:ndraws], log_q[:ndraws]
    if method == "laplace":
        return theta, np.full(ndraws, 1 / ndraws), np.nan, np.nan
    log_p = np.array([log_post(t) for t in theta])
    w, k, ess = psis_weights(log_p - log_q)
    return theta, w, k, ess


def resample_index(w, rng):
    n = len(w)
    u = (rng.uniform() + np.arange(n)) / n
    return np.minimum(np.searchsorted(np.cumsum(w), u, side="right"), n - 1)
