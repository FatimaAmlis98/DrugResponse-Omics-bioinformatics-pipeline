"""Quality-control metrics. Outliers are FLAGGED, never silently removed.

Pre-registered rule: a model is flagged when a QC metric lies more than 3 scaled MADs
from the median of all included models. Flagged models stay in the primary analysis and
are excluded only in a pre-specified sensitivity analysis.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

MAD_THRESHOLD = 3.0


def robust_z(x: pd.Series) -> pd.Series:
    """(x - median) / (1.4826 * MAD); 0 where the MAD is zero."""
    med = x.median()
    mad = stats.median_abs_deviation(x.dropna(), scale="normal")
    if not np.isfinite(mad) or mad == 0:
        return pd.Series(0.0, index=x.index)
    return (x - med) / mad


def expression_sample_qc(expr: pd.DataFrame, detect_log2: float = 1.0) -> pd.DataFrame:
    """Per-model expression QC: detected genes, median level, median correlation to others."""
    corr = expr.T.corr(method="spearman")
    arr = corr.to_numpy(copy=True)
    np.fill_diagonal(arr, np.nan)
    rho = pd.DataFrame(arr, index=corr.index, columns=corr.columns)
    qc = pd.DataFrame({
        "n_genes_detected": (expr >= detect_log2).sum(axis=1),
        "median_log2_tpm": expr.median(axis=1),
        "median_spearman_to_others": rho.median(axis=1),
    })
    flags = []
    for col in qc.columns:
        z = robust_z(qc[col])
        qc[f"robust_z_{col}"] = z.round(3)
        flags.append(z.abs() > MAD_THRESHOLD)
    qc["qc_flag"] = pd.concat(flags, axis=1).any(axis=1)
    return qc


def response_qc(values: pd.Series) -> pd.DataFrame:
    """Robust z-score outlier flags for a response vector (one drug, one metric)."""
    z = robust_z(values)
    return pd.DataFrame({"value": values, "robust_z": z.round(3),
                         "outlier_flag": z.abs() > MAD_THRESHOLD})


def metric_concordance(a: pd.Series, b: pd.Series) -> dict[str, float]:
    """Spearman correlation between two response metrics on shared models."""
    j = pd.concat([a, b], axis=1, join="inner").dropna()
    if len(j) < 4:
        return {"n": len(j), "spearman_rho": float("nan"), "p_value": float("nan")}
    r = stats.spearmanr(j.iloc[:, 0], j.iloc[:, 1])
    return {"n": len(j), "spearman_rho": float(r.statistic), "p_value": float(r.pvalue)}
