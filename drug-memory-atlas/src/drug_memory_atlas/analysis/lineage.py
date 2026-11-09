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
    return {
        "n_clones": int(p.size),
        "shannon": shannon,
        "effective_clones": float(np.exp(shannon)),
        "top_clone_fraction": float(p.max()),
    }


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
    out = pd.DataFrame({"total": total, "mean_ref": x0.mean()})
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


def clone_bootstrap_shares(
    x0: pd.DataFrame,
    c0: pd.Series,
    x1: pd.DataFrame,
    c1: pd.Series,
    n_boot: int,
    rng: np.random.Generator,
    min_cells: int = 3,
    quantiles: tuple[float, float] = (0.025, 0.975),
) -> pd.DataFrame:
    """Percentile intervals for vector_shares, resampling shared clones with replacement.

    Each drawn clone keeps all of its cells in both conditions; duplicates are relabelled so they
    count as separate clones. This reflects clone-sampling variability only, not biological
    replication.
    """
    c0 = c0.reset_index(drop=True)
    c1 = c1.reset_index(drop=True)
    x0 = x0.reset_index(drop=True)
    x1 = x1.reset_index(drop=True)
    n0, n1 = c0.value_counts(), c1.value_counts()
    shared = np.array(sorted(set(n0.index[n0 >= min_cells]) & set(n1.index[n1 >= min_cells])), dtype=object)
    if shared.size == 0:
        raise ValueError("no shared clones to resample")
    idx0 = {k: np.flatnonzero(c0.to_numpy() == k) for k in shared}
    idx1 = {k: np.flatnonzero(c1.to_numpy() == k) for k in shared}
    draws = []
    for _ in range(n_boot):
        pick = rng.choice(shared, size=shared.size, replace=True)
        i0 = np.concatenate([idx0[k] for k in pick])
        i1 = np.concatenate([idx1[k] for k in pick])
        lab0 = np.concatenate([[f"{k}#{j}"] * len(idx0[k]) for j, k in enumerate(pick)])
        lab1 = np.concatenate([[f"{k}#{j}"] * len(idx1[k]) for j, k in enumerate(pick)])
        d = decompose_shift(
            x0.iloc[i0].reset_index(drop=True),
            pd.Series(lab0, dtype=object),
            x1.iloc[i1].reset_index(drop=True),
            pd.Series(lab1, dtype=object),
            min_cells,
        )
        draws.append(vector_shares(d))
    return pd.DataFrame(draws).quantile(list(quantiles))


def split_baseline_concordance(
    n1: np.ndarray, n_a: np.ndarray, n_b: np.ndarray, rng: np.random.Generator, n_splits: int = 200, pc: float = 0.5
) -> dict[str, float]:
    """Concordance of clone fates under two treatments without shared baseline noise.

    Enrichment under A and under B both divide by the clone's round-1 count; using the same observed
    count for both makes its sampling noise appear as a positive correlation. Here each clone's
    round-1 cells are split at random into two halves (binomial thinning, identical to a random split
    of its cells); half 1 is the baseline for A, half 2 for B, so the two enrichments share no
    sampling noise. Spearman rho is averaged over ``n_splits`` random splits; the reported interval
    is the 2.5-97.5% range across splits (split variability, not a confidence interval).
    """
    from scipy.stats import spearmanr

    n1, n_a, n_b = (np.asarray(v, dtype=int) for v in (n1, n_a, n_b))
    if not (n1.shape == n_a.shape == n_b.shape) or n1.size < 5:
        raise ValueError("need matched clone vectors with at least 5 clones")
    rhos = []
    for _ in range(n_splits):
        h1 = rng.binomial(n1, 0.5)
        h2 = n1 - h1
        ea = np.log(n_a + pc) - np.log(h1 + pc)
        eb = np.log(n_b + pc) - np.log(h2 + pc)
        rhos.append(spearmanr(ea, eb)[0])
    rhos = np.asarray(rhos)
    naive = spearmanr(np.log(n_a + pc) - np.log(n1 + pc), np.log(n_b + pc) - np.log(n1 + pc))[0]
    return {
        "rho_split": float(np.nanmean(rhos)),
        "rho_split_low": float(np.nanquantile(rhos, 0.025)),
        "rho_split_high": float(np.nanquantile(rhos, 0.975)),
        "rho_naive_shared_baseline": float(naive),
        "n_clones": int(n1.size),
    }
