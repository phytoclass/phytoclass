"""Variable projection fit for phytoclass on a GPU (CuPy) or CPU (NumPy).

Every sample shares one ratio matrix F, so every per-sample NNLS problem shares
one k x k Gram matrix. The inner solve is therefore exact and branch-free: the
pseudo-inverse of each principal submatrix is computed once per ratio
candidate, every support is evaluated for all samples with one matrix product,
and the feasible support with the lowest objective is kept. The global NNLS
optimum is always among these candidates. The outer bounded search over the
free ratios runs on the CPU with L-BFGS-B; only p x k reductions and the loss
cross the device boundary.
"""

import numpy as np
from scipy.optimize import minimize

MAX_CLASSES = 14


def _backend(device):
    if device == "cpu":
        return np
    try:
        import cupy as cp
    except ImportError as e:
        raise RuntimeError("The GPU backend needs CuPy (pip install cupy-cuda12x).") from e
    if cp.cuda.runtime.getDeviceCount() < 1:
        raise RuntimeError("CuPy found no CUDA device.")
    return cp


class _Problem:
    def __init__(self, s, weights, dtype, device, chunk_size):
        s = np.asarray(s, dtype=np.float64)
        # Small problems run on the CPU: with few samples the GPU only adds latency.
        if device != "cpu" and s.shape[0] < 20000:
            device = "cpu"
        self.xp = _backend(device)
        self.dtype = np.dtype(dtype)
        self.w = np.asarray(weights, dtype=np.float64).reshape(-1)
        self.n, self.p = s.shape
        self.chunk = int(chunk_size)
        # Weighted observations, pigments x samples, resident on the device.
        self.y = self.xp.asarray(np.ascontiguousarray((s * self.w).T), dtype=self.dtype)
        self.yy = float(np.sum((s * self.w) ** 2))
        self.tol = 1e3 * np.finfo(self.dtype).eps

    def _supports(self, gram):
        """Pseudo-inverses of the Gram matrix restricted to every non-empty set of
        classes, zero-padded to k x k and stacked (2^k - 1, k, k). The pseudo-inverse
        of the masked Gram matrix is the padded pseudo-inverse of its block."""
        k = gram.shape[0]
        masks = ((np.arange(1, 2 ** k)[:, None] >> np.arange(k)[None, :]) & 1).astype(bool)
        G = gram[None, :, :] * (masks[:, :, None] & masks[:, None, :])
        return self.xp.asarray(np.linalg.pinv(G), dtype=self.dtype)

    def _nnls(self, b, supports):
        """Exact NNLS for every column of b (k x m) with the shared Gram matrix: the
        least-squares solution on every support at once, then the feasible one with
        the lowest objective. Few large kernels and no device syncs."""
        xp = self.xp
        P = supports
        S, k, _ = P.shape
        m = b.shape[1]
        out = xp.empty((k, m), dtype=self.dtype)
        step = max(256, int(2e8 // (S * k)))      # about 1.6 GB of candidates at a time
        tiny = np.finfo(self.dtype).tiny
        for a in range(0, m, step):
            bb = b[:, a:a + step]
            xs = xp.matmul(P, bb)                                     # (S, k, mm)
            scale = xp.max(xp.abs(xs), axis=1) + tiny
            feasible = xp.min(xs, axis=1) >= -self.tol * scale
            # 0.5 x'Gx - b'x equals -0.5 b'x at the least-squares point on a support.
            f = -0.5 * xp.sum(bb[None, :, :] * xs, axis=1)            # (S, mm)
            f = xp.where(feasible, f, xp.inf)
            j = xp.argmin(f, axis=0)
            cols = xp.arange(bb.shape[1])
            fbest = f[j, cols]
            x = xs[j, :, cols].T                                      # (k, mm)
            out[:, a:a + step] = xp.where((fbest < 0)[None, :], xp.maximum(x, 0), 0)
        return out

    def evaluate(self, F, collect=False):
        """Loss, dLoss/dF and optionally C for a ratio matrix F (k x p)."""
        xp = self.xp
        design = (F * self.w).T  # p x k, float64 on the host
        gram = design.T @ design
        supports = self._supports(gram)
        d = xp.asarray(design, dtype=self.dtype)
        loss = 0.0
        rx = np.zeros((self.p, F.shape[0]))
        cols = [] if collect else None
        for first in range(0, self.n, self.chunk):
            y = self.y[:, first:first + self.chunk]
            x = self._nnls(d.T @ y, supports)
            r = d @ x - y
            loss += float(_host(xp, xp.sum(r * r, dtype=np.float64)))
            rx += np.asarray(_host(xp, r @ x.T), dtype=np.float64)
            if collect:
                cols.append(_host(xp, x).astype(np.float64))
        loss *= 0.5
        grad_f = rx.T * self.w  # Danskin: dLoss/dF = W (C' R), k x p
        C = np.concatenate(cols, axis=1).T if collect else None
        return loss, grad_f, C


def _host(xp, a):
    return a.get() if xp is not np else a


def solve(s, weights, lower, upper, initial, maxit, chunk_size=262144,
          device="cuda", dtype="float64"):
    lower, upper, initial = [np.asarray(a, dtype=np.float64) for a in (lower, upper, initial)]
    if lower.shape[0] > MAX_CLASSES:
        raise ValueError(f"The exact inner solve supports at most {MAX_CLASSES} classes.")
    prob = _Problem(s, weights, dtype, device, chunk_size)
    free = upper > lower
    span = (upper - lower)[free]

    def build(par):
        F = lower.copy()
        F[free] = lower[free] + span * par
        return F

    converged, message = True, "All ratios fixed"
    par = (initial[free] - lower[free]) / span if free.any() else np.zeros(0)
    if free.any():
        scale = prob.yy if prob.yy > 0 else 1.0
        cache = {}

        def fun(p):
            key = p.tobytes()
            if key not in cache:
                cache.clear()
                loss, g, _ = prob.evaluate(build(p))
                cache[key] = (loss / scale, g[free] * span / scale)
            return cache[key]

        opt = minimize(fun, par, jac=True, method="L-BFGS-B",
                       bounds=[(0.0, 1.0)] * len(par),
                       options=dict(maxiter=int(maxit), ftol=100 * np.finfo(float).eps,
                                    gtol=1e-9))
        par, converged, message = opt.x, bool(opt.success), str(opt.message)
    F = build(par)
    loss, _, C = prob.evaluate(F, collect=True)
    return dict(C=C, F=F, loss=loss, converged=converged, message=message)
