"""Persistence and reversibility metrics computed from effect sizes on a shared scale.

Conventions:
- ``beta_treat``: effect of treatment vs its reference (e.g. on-treatment vs vehicle), log2 scale.
- ``beta_wd``: effect of the post-withdrawal condition vs its reference, log2 scale.
Both must be estimated against comparable references; the caller is responsible for that and
must record which contrasts were used. These functions refuse to produce numbers when the
ratio would be uninterpretable (master prompt Part 7.4).
"""

from __future__ import annotations

from enum import StrEnum

import numpy as np
import pandas as pd


class PersistenceCall(StrEnum):
    not_estimable = "not_estimable"  # treatment effect too small or missing
    opposite_direction = "opposite_direction"  # sign flip after withdrawal (overshoot/rebound)
    reversed = "reversed"  # P below the reversal threshold
    partial = "partial"
    persistent = "persistent"  # P at or above the persistence threshold


def persistence_ratio(
    beta_treat: np.ndarray | pd.Series,
    beta_wd: np.ndarray | pd.Series,
    se_treat: np.ndarray | pd.Series | None = None,
    min_abs_treat: float = 1.0,
    min_z_treat: float = 3.0,
) -> np.ndarray:
    """P_g = beta_wd / beta_treat, or NaN where the denominator is unstable.

    The ratio is returned only when |beta_treat| >= ``min_abs_treat`` (log2 fold change) and,
    if ``se_treat`` is given, |beta_treat / se_treat| >= ``min_z_treat``. Opposite signs give a
    negative ratio; classify_persistence labels those separately instead of treating them as
    "low persistence".
    """
    bt = np.asarray(beta_treat, dtype=float)
    bw = np.asarray(beta_wd, dtype=float)
    if bt.shape != bw.shape:
        raise ValueError("beta_treat and beta_wd must have the same shape")
    ok = np.isfinite(bt) & np.isfinite(bw) & (bt != 0) & (np.abs(bt) >= min_abs_treat)
    if se_treat is not None:
        se = np.asarray(se_treat, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            ok &= np.abs(bt / se) >= min_z_treat
    out = np.full(bt.shape, np.nan)
    out[ok] = bw[ok] / bt[ok]
    return out


def classify_persistence(
    ratio: np.ndarray | pd.Series, persistent_at: float = 0.5, reversed_below: float = 0.2
) -> np.ndarray:
    """Label each persistence ratio. Thresholds are analysis parameters, recorded with results."""
    if not 0 <= reversed_below < persistent_at:
        raise ValueError("need 0 <= reversed_below < persistent_at")
    r = np.asarray(ratio, dtype=float)
    labels = np.full(r.shape, PersistenceCall.not_estimable.value, dtype=object)
    finite = np.isfinite(r)
    labels[finite & (r < 0)] = PersistenceCall.opposite_direction.value
    labels[finite & (r >= 0) & (r < reversed_below)] = PersistenceCall.reversed.value
    labels[finite & (r >= reversed_below) & (r < persistent_at)] = PersistenceCall.partial.value
    labels[finite & (r >= persistent_at)] = PersistenceCall.persistent.value
    return labels


def reversibility_summary(beta_treat: np.ndarray | pd.Series, beta_wd: np.ndarray | pd.Series) -> dict[str, float]:
    """Profile-level reversibility over a set of treatment-responsive genes.

    Returns:
      residual_fraction: ||beta_wd|| / ||beta_treat|| (0 = back to reference, 1 = as altered as on treatment)
      projection: (beta_wd . beta_treat) / ||beta_treat||^2, the share of the treatment signature that remains
      cosine: cosine similarity of the two effect vectors (direction only; high cosine is NOT full recovery)
      n_genes: number of genes used
    """
    bt = np.asarray(beta_treat, dtype=float)
    bw = np.asarray(beta_wd, dtype=float)
    ok = np.isfinite(bt) & np.isfinite(bw)
    bt, bw = bt[ok], bw[ok]
    if bt.size == 0 or not np.any(bt):
        raise ValueError("no usable treatment effects")
    nt, nw = np.linalg.norm(bt), np.linalg.norm(bw)
    return {
        "residual_fraction": float(nw / nt),
        "projection": float(bw @ bt / nt**2),
        "cosine": float(bw @ bt / (nt * nw)) if nw > 0 else float("nan"),
        "n_genes": int(bt.size),
    }
