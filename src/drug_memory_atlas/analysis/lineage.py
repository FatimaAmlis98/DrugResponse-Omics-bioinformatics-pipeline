"""Clonal composition and the selection vs within-lineage decomposition of expression shifts.

For a cell-level quantity x (a gene, or a signature score), with clones k, frequencies w0_k / w1_k
and clone means m0_k / m1_k in a reference (0) and a later condition (1):

    total shift  D = mean_1(x) - mean_0(x)
                   = sum_k (w1_k - w0_k) * m0_k            [selection: composition change, reference states]
                   + sum_k w1_k * (m1_k - m0_k)            [within-lineage: state change of the same clones]
                   + remainder                              [clones not observed in both conditions]

The selection and within-lineage terms are computed over clones observed in both conditions with at
least ``min_cells`` cells in each; frequencies are renormalised over those clones, so the remainder
captures the contribution of clones that were lost or newly detected (including sampling dropout).
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def clone_frequencies(clone_ids: pd.Series) -> pd.Series:
    """Relative frequency of each assigned clone (unassigned cells excluded)."""
    c = clone_ids.dropna()
    if c.empty:
        raise ValueError("no assigned cells")
    return c.value_counts(normalize=True)


def diversity(freqs: pd.Series) -> dict[str, float]:
    p = freqs.to_numpy()
    p = p[p > 0]
    shannon = float(-(p * np.log(p)).sum())
    return {"n_clones": int(p.size), "shannon": shannon, "effective_clones": float(np.exp(shannon)),
            "top_clone_fraction": float(p.max())}


def decompose_shift(
    x0: pd.DataFrame, clones0: pd.Series, x1: pd.DataFrame, clones1: pd.Series, min_cells: int = 3
) -> pd.DataFrame:
    """Shift-share decomposition for each column of x (cells x features).

    x0/x1: cell-level values for reference and later condition; clones0/clones1: clone id per cell
    (NaN = unassigned; unassigned cells are excluded from every term so the identity holds on
    assigned cells). Returns per-feature: total, selection, within_lineage, remainder, n_shared_clones.
    """
    keep0, keep1 = clones0.notna().to_numpy(), clones1.notna().to_numpy()
    x0, c0 = x0.loc[keep0], clones0[keep0].to_numpy()
    x1, c1 = x1.loc[keep1], clones1[keep1].to_numpy()
    if len(x0) == 0 or len(x1) == 0:
        raise ValueError("no assigned cells in one of the conditions")
    n0 = pd.Series(c0).value_counts()
    n1 = pd.Series(c1).value_counts()
    shared = sorted(set(n0.index[n0 >= min_cells]) & set(n1.index[n1 >= min_cells]))
    total = x1.mean() - x0.mean()
    out = pd.DataFrame({"total": total})
    if not shared:
        out["selection"] = np.nan
        out["within_lineage"] = np.nan
        out["remainder"] = total
        out["n_shared_clones"] = 0
        return out
    m0 = x0.groupby(c0).mean().loc[shared]
    m1 = x1.groupby(c1).mean().loc[shared]
    w0 = n0.loc[shared] / n0.loc[shared].sum()
    w1 = n1.loc[shared] / n1.loc[shared].sum()
    out["selection"] = m0.mul(w1 - w0, axis=0).sum()
    out["within_lineage"] = (m1 - m0).mul(w1, axis=0).sum()
    out["remainder"] = out["total"] - out["selection"] - out["within_lineage"]
    out["n_shared_clones"] = len(shared)
    out["shared_cell_fraction_0"] = n0.loc[shared].sum() / n0.sum()
    out["shared_cell_fraction_1"] = n1.loc[shared].sum() / n1.sum()
    return out


def vector_shares(dec: pd.DataFrame) -> dict[str, float]:
    """Project each component onto the total shift vector: shares sum to 1 across features."""
    t = dec["total"].to_numpy()
    tt = float(t @ t)
    if tt == 0:
        raise ValueError("zero total shift")
    return {k: float(dec[k].to_numpy() @ t / tt) for k in ["selection", "within_lineage", "remainder"]}
