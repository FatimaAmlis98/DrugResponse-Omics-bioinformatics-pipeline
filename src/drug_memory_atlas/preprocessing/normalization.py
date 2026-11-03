"""Depth equalisation and normalisation for single-cell counts."""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp


def downsample_cells(X: sp.spmatrix, depth: int, rng: np.random.Generator) -> tuple[sp.csr_matrix, np.ndarray]:
    """Downsample each cell to exactly ``depth`` UMIs without replacement.

    Cells with fewer than ``depth`` UMIs are dropped; ``keep`` marks the retained input rows.
    Requires raw integer counts.
    """
    X = sp.csr_matrix(X)
    if X.nnz and not np.all(X.data == np.round(X.data)):
        raise ValueError("downsampling requires raw integer counts")
    X = X.astype(np.int64)
    totals = np.asarray(X.sum(1)).ravel()
    keep = totals >= depth
    rows, cols, vals = [], [], []
    for out_i, i in enumerate(np.flatnonzero(keep)):
        lo, hi = X.indptr[i], X.indptr[i + 1]
        idx, cnt = X.indices[lo:hi], X.data[lo:hi]
        picked = rng.choice(np.repeat(np.arange(len(idx)), cnt), size=depth, replace=False)
        u, c = np.unique(picked, return_counts=True)
        rows.append(np.full(len(u), out_i))
        cols.append(idx[u])
        vals.append(c)
    if not rows:
        return sp.csr_matrix((0, X.shape[1])), keep
    Y = sp.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(int(keep.sum()), X.shape[1])
    )
    return Y, keep


def log_normalize_fixed_depth(Y: sp.spmatrix, depth: int, scale: float = 1e4) -> np.ndarray:
    """log1p(counts / depth * scale) for cells that all have exactly ``depth`` UMIs."""
    return np.log1p(np.asarray(Y.todense(), dtype=np.float64) / depth * scale)
