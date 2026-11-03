"""Benjamini-Hochberg FDR within explicitly named test families."""

from __future__ import annotations

import numpy as np
import pandas as pd


def bh_adjust(pvalues: np.ndarray | pd.Series) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values. NaNs are kept as NaN and excluded from m."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return out
    if ((p[ok] < 0) | (p[ok] > 1)).any():
        raise ValueError("p-values must lie in [0, 1]")
    pv = p[ok]
    m = pv.size
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(m)
    res[order] = np.minimum(adj, 1.0)
    out[ok] = res
    return out


def bh_by_family(df: pd.DataFrame, p_col: str, family_cols: list[str], out_col: str = "padj") -> pd.DataFrame:
    """Apply BH separately within each family (e.g. study x contrast), recording the family."""
    if not family_cols:
        raise ValueError("name the testing family explicitly (e.g. ['study_id', 'contrast'])")
    df = df.copy()
    df[out_col] = np.nan
    for _, sub in df.groupby(family_cols, dropna=False):
        df.loc[sub.index, out_col] = bh_adjust(sub[p_col])
    df["testing_family"] = df[family_cols].astype(str).agg("|".join, axis=1)
    return df
