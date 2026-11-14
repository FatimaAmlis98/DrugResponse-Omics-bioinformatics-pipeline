"""Covariate comparison between two gene sets (essentiality, expression, pleiotropy, ...)."""

from __future__ import annotations

from collections.abc import Iterable, Sequence

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests


def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    """P(X > Y) - P(X < Y), computed from the Mann-Whitney U statistic."""
    u = mannwhitneyu(x, y, alternative="two-sided").statistic
    return float(2 * u / (len(x) * len(y)) - 1)


def _is_binary(s: pd.Series) -> bool:
    v = pd.unique(s.dropna())
    return pd.api.types.is_bool_dtype(s) or (len(v) <= 2 and set(map(float, v)) <= {0.0, 1.0})


def compare_covariates(covariates: pd.DataFrame, set_a: Sequence[str], set_b: Sequence[str],
                       columns: Iterable[str] | None = None, label_a: str = "A", label_b: str = "B",
                       fdr_method: str = "fdr_bh") -> pd.DataFrame:
    """Compare each covariate column between two gene sets.

    ``covariates`` is indexed by ORF. Binary columns (bool or 0/1): Fisher's exact test,
    effect = odds ratio, summaries = proportion. Other numeric columns: two-sided
    Mann-Whitney U, effect = Cliff's delta (A vs B), summaries = median. Missing values are
    dropped per covariate and the non-missing n is reported. q-values are across covariates.
    """
    cols = list(columns) if columns is not None else list(covariates.columns)
    a = covariates.reindex(pd.Index(pd.unique(np.asarray(list(set_a)))))
    b = covariates.reindex(pd.Index(pd.unique(np.asarray(list(set_b)))))
    recs = []
    for c in cols:
        xa, xb = a[c].dropna(), b[c].dropna()
        rec = {"covariate": c, "set_a": label_a, "set_b": label_b, "n_a": len(xa), "n_b": len(xb)}
        if len(xa) == 0 or len(xb) == 0:
            recs.append({**rec, "test": "none", "p_value": np.nan})
            continue
        if _is_binary(covariates[c]):
            xa, xb = xa.astype(float), xb.astype(float)
            t = [[int(xa.sum()), int(len(xa) - xa.sum())], [int(xb.sum()), int(len(xb) - xb.sum())]]
            res = fisher_exact(t)
            recs.append({**rec, "test": "fisher_exact", "summary": "proportion", "value_a": xa.mean(),
                         "value_b": xb.mean(), "effect_name": "odds_ratio", "effect": float(res.statistic),
                         "p_value": float(res.pvalue)})
        else:
            xa, xb = xa.astype(float).to_numpy(), xb.astype(float).to_numpy()
            res = mannwhitneyu(xa, xb, alternative="two-sided")
            recs.append({**rec, "test": "mann_whitney_u", "summary": "median", "value_a": float(np.median(xa)),
                         "value_b": float(np.median(xb)), "effect_name": "cliffs_delta",
                         "effect": cliffs_delta(xa, xb), "p_value": float(res.pvalue)})
    out = pd.DataFrame(recs)
    ok = out["p_value"].notna()
    out["q_value"] = np.nan
    if ok.any():
        out.loc[ok, "q_value"] = multipletests(out.loc[ok, "p_value"], method=fdr_method)[1]
    return out
