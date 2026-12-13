"""Profiled least-squares evaluator shared by every fitting function.

For a ratio matrix F (classes x pigments), each sample's class abundances are
the exact non-negative least-squares solution, and the gradient of the summed
loss with respect to F follows from Danskin's theorem. Small problems on the
CPU are solved sample by sample with an active-set NNLS. Large problems, and
all problems on a GPU, use the fact that every sample shares one Gram matrix:
the least-squares solution on each class support is computed for all samples
with one matrix product, and the feasible support with the lowest objective is
kept. The global NNLS optimum is always among these candidates.
"""
import itertools

import numpy as np
from scipy.optimize import nnls as _nnls

MAX_ENUM_CLASSES = 14
_SAMPLEWISE_LIMIT = 2000


def get_backend(device):
    if device == "cpu":
        return np
    if device != "cuda":
        raise ValueError("device must be 'cpu' or 'cuda'.")
    try:
        import cupy as cp
    except ImportError as e:
        raise RuntimeError("The GPU backend needs CuPy (pip install cupy-cuda12x).") from e
    if cp.cuda.runtime.getDeviceCount() < 1:
        raise RuntimeError("CuPy found no CUDA device.")
    return cp


def _host(xp, a):
    return a.get() if xp is not np else a


class Problem:
    """Loss, gradient and abundances for one set of samples.

    Parameters
    ----------
    s : array (samples x pigments), concentrations in the units being fitted.
    weights : array (pigments,), residual multipliers.
    """

    def __init__(self, s, weights, dtype="float64", device="cpu", chunk_size=4096):
        self.xp = get_backend(device)
        self.dtype = np.dtype(dtype)
        self.w = np.asarray(weights, dtype=np.float64).reshape(-1)
        s = np.asarray(s, dtype=np.float64)
        self.n, self.p = s.shape
        self.chunk = int(chunk_size)
        y = np.ascontiguousarray((s * self.w).T)  # pigments x samples
        self.y_host = y
        self.y = self.xp.asarray(y, dtype=self.dtype) if self.xp is not np else y.astype(self.dtype)
        self.tol = 1e3 * np.finfo(self.dtype).eps

    # -- inner solves --------------------------------------------------------
    def _supports(self, gram):
        k = gram.shape[0]
        out = []
        for r in range(1, k + 1):
            for idx in itertools.combinations(range(k), r):
                idx = list(idx)
                block = np.linalg.pinv(gram[np.ix_(idx, idx)])
                out.append((self.xp.asarray(idx), self.xp.asarray(block, dtype=self.dtype)))
        return out

    def _enumerated(self, b, supports):
        xp = self.xp
        k, m = b.shape
        best_x = xp.zeros((k, m), dtype=self.dtype)
        best_f = xp.zeros(m, dtype=self.dtype)
        for idx, block in supports:
            bs = b[idx]
            xs = block @ bs
            scale = xp.max(xp.abs(xs), axis=0) + np.finfo(self.dtype).tiny
            feasible = xp.min(xs, axis=0) >= -self.tol * scale
            f = -0.5 * xp.sum(bs * xs, axis=0)
            better = feasible & (f < best_f)
            if not bool(xp.any(better)):
                continue
            cand = xp.zeros((k, m), dtype=self.dtype)
            cand[idx] = xs
            best_x = xp.where(better[None, :], cand, best_x)
            best_f = xp.where(better, f, best_f)
        return xp.maximum(best_x, 0)

    def _samplewise(self, design, y):
        out = np.empty((design.shape[1], y.shape[1]))
        for j in range(y.shape[1]):
            out[:, j] = _nnls(design, y[:, j])[0]
        return out

    def solve(self, F, y):
        """Exact NNLS abundances (classes x samples) for weighted pigments y (pigments x samples)."""
        xp = self.xp
        F = np.asarray(F, dtype=np.float64)
        design = (F * self.w).T
        y = np.asarray(y, dtype=np.float64)
        if xp is np and (y.shape[1] <= _SAMPLEWISE_LIMIT or F.shape[0] > MAX_ENUM_CLASSES):
            return self._samplewise(design, y)
        supports = self._supports(design.T @ design)
        d = xp.asarray(design, dtype=self.dtype)
        yd = xp.asarray(y, dtype=self.dtype)
        return np.asarray(_host(xp, self._enumerated(d.T @ yd, supports)), dtype=np.float64)

    def evaluate(self, F, collect=False):
        """Return (loss, dLoss/dF, C or None) for ratio matrix F (k x p)."""
        xp = self.xp
        F = np.asarray(F, dtype=np.float64)
        k = F.shape[0]
        design = (F * self.w).T  # p x k
        samplewise = xp is np and (self.n <= _SAMPLEWISE_LIMIT or k > MAX_ENUM_CLASSES)
        if not samplewise and k > MAX_ENUM_CLASSES:
            raise ValueError(f"The GPU solve supports at most {MAX_ENUM_CLASSES} classes.")
        supports = None if samplewise else self._supports(design.T @ design)
        d = design if samplewise else xp.asarray(design, dtype=self.dtype)
        loss = 0.0
        rx = np.zeros((self.p, k))
        cols = [] if collect else None
        for first in range(0, self.n, self.chunk):
            if samplewise:
                y = self.y_host[:, first:first + self.chunk]
                x = self._samplewise(design, y)
            else:
                y = self.y[:, first:first + self.chunk]
                x = self._enumerated(d.T @ y, supports)
            r = d @ x - y
            loss += float(_host(xp, xp.sum(r * r, dtype=np.float64)))
            rx += np.asarray(_host(xp, r @ x.T), dtype=np.float64)
            if collect:
                cols.append(np.asarray(_host(xp, x), dtype=np.float64))
        grad = rx.T * self.w  # k x p
        C = np.concatenate(cols, axis=1).T if collect else None
        return 0.5 * loss, grad, C
