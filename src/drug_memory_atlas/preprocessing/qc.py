"""Dataset-aware single-cell QC: per-sample MAD thresholds, every removal reason recorded."""

from __future__ import annotations

import numpy as np
import pandas as pd


def _mad_bounds(x: np.ndarray, nmads: float) -> tuple[float, float]:
    med = np.median(x)
    mad = np.median(np.abs(x - med)) * 1.4826
    return med - nmads * mad, med + nmads * mad


def qc_metrics(adata) -> None:
    """Add total_counts, n_genes, pct_mito, pct_ribo to adata.obs (in place)."""
    X = adata.X
    adata.obs["total_counts"] = np.asarray(X.sum(1)).ravel()
    adata.obs["n_genes"] = np.asarray((X > 0).sum(1)).ravel()
    names = adata.var_names.str.upper()
    for key, mask in [("pct_mito", names.str.startswith("MT-")), ("pct_ribo", names.str.match(r"^RP[SL]\d"))]:
        sub = np.asarray(X[:, np.asarray(mask)].sum(1)).ravel()
        adata.obs[key] = 100 * sub / np.maximum(adata.obs["total_counts"].to_numpy(), 1)


def flag_low_quality(
    obs: pd.DataFrame, sample_col: str = "sample_id", nmads: float = 4.0, max_mito_floor: float = 10.0
) -> pd.DataFrame:
    """Return per-cell boolean reason columns and a 'qc_pass' column.

    Thresholds are computed separately in each sample (no universal cutoffs):
      - log1p(total_counts) and log1p(n_genes) below median - nmads * MAD   -> low_counts / low_genes
      - log1p(total_counts) above median + nmads * MAD                       -> high_counts (doublet-like)
      - pct_mito above max(median + nmads * MAD, max_mito_floor)            -> high_mito
    """
    out = pd.DataFrame(index=obs.index)
    for col in ["low_counts", "low_genes", "high_counts", "high_mito"]:
        out[col] = False
    thresholds = []
    for s, idx in obs.groupby(sample_col, observed=True).groups.items():
        o = obs.loc[idx]
        lc, hc = _mad_bounds(np.log1p(o.total_counts.to_numpy()), nmads)
        lg, _ = _mad_bounds(np.log1p(o.n_genes.to_numpy()), nmads)
        _, hm = _mad_bounds(o.pct_mito.to_numpy(), nmads)
        hm = max(hm, max_mito_floor)
        out.loc[idx, "low_counts"] = np.log1p(o.total_counts) < lc
        out.loc[idx, "high_counts"] = np.log1p(o.total_counts) > hc
        out.loc[idx, "low_genes"] = np.log1p(o.n_genes) < lg
        out.loc[idx, "high_mito"] = o.pct_mito > hm
        thresholds.append(
            {
                sample_col: s,
                "min_counts": float(np.expm1(lc)),
                "max_counts": float(np.expm1(hc)),
                "min_genes": float(np.expm1(lg)),
                "max_pct_mito": float(hm),
            }
        )
    out["qc_pass"] = ~out[["low_counts", "low_genes", "high_counts", "high_mito"]].any(axis=1)
    out.attrs["thresholds"] = pd.DataFrame(thresholds)
    return out


def qc_summary(obs: pd.DataFrame, flags: pd.DataFrame, sample_col: str = "sample_id") -> pd.DataFrame:
    """Cells before/after filtering and removals by reason, per sample."""
    df = flags.join(obs[[sample_col]])
    g = df.groupby(sample_col, observed=True)
    summ = pd.DataFrame(
        {
            "cells_before": g.size(),
            "removed_low_counts": g.low_counts.sum(),
            "removed_low_genes": g.low_genes.sum(),
            "removed_high_counts": g.high_counts.sum(),
            "removed_high_mito": g.high_mito.sum(),
            "cells_after": g.qc_pass.sum(),
        }
    )
    summ["fraction_retained"] = summ.cells_after / summ.cells_before
    return summ
