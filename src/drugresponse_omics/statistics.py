"""Statistical primitives: vectorised Spearman, CIs, BH-FDR, partial Spearman, MWU."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(p: np.ndarray | pd.Series) -> np.ndarray:
    """Benjamini–Hochberg adjusted p-values (NaNs preserved)."""
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    m = ok.sum()
    if m == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(m)
    adj[order] = np.minimum(ranked, 1.0)
    out[ok] = adj
    return out


def _rank_matrix(x: np.ndarray) -> np.ndarray:
    return stats.rankdata(x, axis=0)


def spearman_matrix(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Spearman ρ between every column of X (n × p) and every column of Y (n × k) → p × k.

    Fast path for resampling (no p-values). Constant columns give NaN.
    """
    rx = _rank_matrix(np.asarray(X, float))
    ry = _rank_matrix(np.asarray(Y, float).reshape(len(X), -1))
    with np.errstate(invalid="ignore", divide="ignore"):
        rx = (rx - rx.mean(0)) / rx.std(0)
        ry = (ry - ry.mean(0)) / ry.std(0)
    return rx.T @ ry / len(X)


def spearman_many(X: pd.DataFrame, y: pd.Series) -> pd.DataFrame:
    """Spearman ρ of every column of ``X`` with ``y`` (rows aligned; no missing values).

    p-values use the t approximation with n-2 df (identical to scipy.stats.spearmanr for
    n > ~10). 95 % CIs use the Fisher z transform with the Bonett–Wright standard error
    sqrt((1 + ρ²/2) / (n - 3)).
    """
    if X.isna().any().any() or y.isna().any():
        raise ValueError("spearman_many requires complete data")
    X, y = X.loc[y.index], y
    n = len(y)
    rx = _rank_matrix(X.to_numpy(float))
    ry = stats.rankdata(y.to_numpy(float))
    rx = (rx - rx.mean(0)) / rx.std(0, ddof=0)
    ry = (ry - ry.mean()) / ry.std(ddof=0)
    rho = np.clip((rx * ry[:, None]).mean(0), -1, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = rho * np.sqrt((n - 2) / (1 - rho ** 2))
    p = 2 * stats.t.sf(np.abs(t), n - 2)
    se = np.sqrt((1 + rho ** 2 / 2) / (n - 3))
    z = np.arctanh(np.clip(rho, -0.999999, 0.999999))
    return pd.DataFrame({"rho": rho, "ci_low": np.tanh(z - 1.96 * se),
                         "ci_high": np.tanh(z + 1.96 * se), "p_value": p, "n": n},
                        index=X.columns)


def partial_spearman_many(X: pd.DataFrame, y: pd.Series, covariate: pd.Series) -> pd.DataFrame:
    """Spearman ρ between X and y after regressing ranks on a (binary/numeric) covariate.

    Ranks of each variable are residualised on the covariate by OLS; the Pearson
    correlation of residual ranks is reported with df = n - 3.
    """
    n = len(y)
    c = np.column_stack([np.ones(n), covariate.loc[y.index].to_numpy(float)])
    hat = c @ np.linalg.pinv(c)
    rx = _rank_matrix(X.loc[y.index].to_numpy(float))
    ry = stats.rankdata(y.to_numpy(float))
    ex = rx - hat @ rx
    ey = ry - hat @ ry
    ex = (ex - ex.mean(0)) / ex.std(0, ddof=0)
    ey = (ey - ey.mean()) / ey.std(ddof=0)
    r = np.clip((ex * ey[:, None]).mean(0), -1, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = r * np.sqrt((n - 3) / (1 - r ** 2))
    p = 2 * stats.t.sf(np.abs(t), n - 3)
    return pd.DataFrame({"partial_rho": r, "partial_p_value": p}, index=X.columns)


def mannwhitney_many(X: pd.DataFrame, group_a: pd.Index, group_b: pd.Index) -> pd.DataFrame:
    """Two-sided Mann–Whitney U per column; effect = mean(a) − mean(b) and rank-biserial."""
    a, b = X.loc[group_a].to_numpy(float), X.loc[group_b].to_numpy(float)
    res = stats.mannwhitneyu(a, b, axis=0, alternative="two-sided")
    rbc = 2 * res.statistic / (a.shape[0] * b.shape[0]) - 1
    return pd.DataFrame({"mean_diff_log2": a.mean(0) - b.mean(0), "rank_biserial": rbc,
                         "p_value": res.pvalue, "n_a": a.shape[0], "n_b": b.shape[0]},
                        index=X.columns)
