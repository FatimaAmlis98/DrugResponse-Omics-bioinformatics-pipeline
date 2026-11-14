"""Covariate-matched permutation tests with bootstrap confidence intervals.

Two designs are provided:

``matched_permutation_test``
    Is a gene set different from random gene sets of the same size and the same covariate
    composition? Null sets are drawn from a background, stratum by stratum, so that every
    null set has exactly as many genes in each covariate stratum as the test set.

``two_set_permutation_test``
    Do two disjoint gene sets differ? Labels are permuted *within* covariate strata, which
    keeps both set sizes and each set's per-stratum counts fixed.

Statistics can be a per-gene ``pd.Series`` (the set statistic is then the mean) or any
callable ``f(genes: np.ndarray) -> float`` (e.g. within-set profile similarity). Callables
must accept arrays containing duplicate genes (used by the bootstrap).

Empirical p-values use the (b + 1) / (n + 1) estimator, so they are never zero.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd

Statistic = Callable[[np.ndarray], float] | pd.Series
ALTERNATIVES = ("two-sided", "greater", "less")


@dataclass
class PermutationResult:
    test: str
    observed: float
    null_mean: float
    null_sd: float
    effect: float          # observed - null_mean (one-set) or stat(A) - stat(B) (two-set)
    effect_z: float        # effect / null_sd
    ci_low: float          # bootstrap percentile CI for ``effect``
    ci_high: float
    p_value: float
    alternative: str
    n_set: int
    n_set_b: int | None
    n_dropped: int         # input genes not usable (not in background / missing value or covariate)
    n_background: int
    n_strata: int
    matched_on: str
    n_perm: int
    n_boot: int
    seed: int

    def as_dict(self) -> dict:
        return asdict(self)


# --------------------------------------------------------------------------- helpers


def make_strata(covariate: pd.Series | pd.DataFrame | None, index: pd.Index, n_bins: int = 10) -> pd.Series:
    """Assign each gene in ``index`` to a stratum.

    Numeric covariates with more than ``n_bins`` distinct values are cut into quantile bins
    computed over ``index``; others (bool, categorical, few-valued numeric) are used as-is.
    A DataFrame gives the joint strata of all its columns. Genes with a missing covariate
    get NaN. ``covariate=None`` puts every gene in one stratum.
    """
    if covariate is None:
        return pd.Series("all", index=index)
    cov = covariate.to_frame() if isinstance(covariate, pd.Series) else covariate
    cov = cov.reindex(index)
    parts = []
    for c in cov.columns:
        col = cov[c]
        if pd.api.types.is_numeric_dtype(col) and not pd.api.types.is_bool_dtype(col) \
                and col.nunique(dropna=True) > n_bins:
            lab = pd.qcut(col.rank(method="first"), q=n_bins, labels=False)
        else:
            lab = col
        parts.append(lab.astype(object).where(lab.notna(), None).map(lambda v: None if v is None else str(v)))
    out = parts[0]
    for p in parts[1:]:
        out = pd.Series([None if (a is None or b is None) else f"{a}|{b}" for a, b in zip(out, p)], index=index)
    return out


def _as_callable(statistic: Statistic) -> tuple[Callable[[np.ndarray], float], pd.Series | None]:
    if isinstance(statistic, pd.Series):
        s = statistic.astype(float)
        return (lambda g: float(s.reindex(g).mean())), s
    if callable(statistic):
        return statistic, None
    raise TypeError("statistic must be a pd.Series or a callable")


def _p_value(null: np.ndarray, observed: float, center: float, alternative: str) -> float:
    null = null[~np.isnan(null)]
    n = len(null)
    if alternative == "two-sided":
        b = np.sum(np.abs(null - center) >= abs(observed - center) - 1e-12)
    elif alternative == "greater":
        b = np.sum(null >= observed - 1e-12)
    elif alternative == "less":
        b = np.sum(null <= observed + 1e-12)
    else:
        raise ValueError(f"alternative must be one of {ALTERNATIVES}")
    return float((b + 1) / (n + 1))


def _usable(genes, background: pd.Index, strata: pd.Series, values: pd.Series | None) -> np.ndarray:
    g = pd.Index(pd.unique(np.asarray(list(genes))))
    g = g[g.isin(background)]
    g = g[strata.reindex(g).notna().to_numpy()]
    if values is not None:
        g = g[values.reindex(g).notna().to_numpy()]
    return g.to_numpy()


def _strata_name(covariate) -> str:
    if covariate is None:
        return "none"
    if isinstance(covariate, pd.DataFrame):
        return "+".join(map(str, covariate.columns))
    return str(covariate.name)


# --------------------------------------------------------------------------- one-set test


def matched_permutation_test(set_genes: Sequence[str], background: Sequence[str], statistic: Statistic,
                             covariate: pd.Series | pd.DataFrame | None = None, n_bins: int = 10,
                             n_perm: int = 10_000, n_boot: int = 2_000, alternative: str = "two-sided",
                             ci: float = 0.95, seed: int = 0) -> PermutationResult:
    """Compare a gene set to covariate-matched random gene sets drawn from ``background``.

    The test set is first restricted to genes in the background with a non-missing covariate
    (and non-missing value when ``statistic`` is a Series); dropped genes are counted in
    ``n_dropped``. Each null set has the same size and the same number of genes in every
    covariate stratum as the restricted test set; genes are sampled without replacement from
    the background stratum (which includes the test genes themselves, i.e. the null is
    "random genes from the background").

    ``effect`` = observed - mean(null); its CI comes from resampling test-set genes with
    replacement within strata (null mean held fixed).
    """
    if alternative not in ALTERNATIVES:
        raise ValueError(f"alternative must be one of {ALTERNATIVES}")
    rng = np.random.default_rng(seed)
    stat, values = _as_callable(statistic)
    bg = pd.Index(pd.unique(np.asarray(list(background))))
    strata = make_strata(covariate, bg, n_bins)
    if values is not None:
        keep = values.reindex(bg).notna().to_numpy()
        bg, strata = bg[keep], strata[keep]
    keep = strata.notna().to_numpy()
    bg, strata = bg[keep], strata[keep]
    n_in = len(pd.unique(np.asarray(list(set_genes))))
    sg = _usable(set_genes, bg, strata, values)
    if len(sg) == 0:
        raise ValueError("no usable genes in the test set")
    s_strata = strata.reindex(sg)
    pools = {s: bg[(strata == s).to_numpy()].to_numpy() for s in s_strata.unique()}
    need = s_strata.value_counts()
    for s, k in need.items():
        if k > len(pools[s]):
            raise ValueError(f"stratum {s!r} needs {k} genes but background has {len(pools[s])}")

    observed = stat(sg)
    # fast path for per-gene means: work on value arrays
    if values is not None:
        pool_vals = {s: values.reindex(pools[s]).to_numpy(dtype=float) for s in pools}
        null = np.empty(n_perm)
        for i in range(n_perm):
            tot = 0.0
            for s, k in need.items():
                tot += pool_vals[s][rng.choice(len(pool_vals[s]), size=k, replace=False)].sum()
            null[i] = tot / len(sg)
    else:
        null = np.empty(n_perm)
        for i in range(n_perm):
            draw = np.concatenate([rng.choice(pools[s], size=k, replace=False) for s, k in need.items()])
            null[i] = stat(draw)
    null_mean = float(np.nanmean(null))
    null_sd = float(np.nanstd(null, ddof=1))
    p = _p_value(null, observed, null_mean, alternative)

    by_stratum = {s: sg[(s_strata == s).to_numpy()] for s in need.index}
    boots = np.empty(n_boot)
    for i in range(n_boot):
        res = np.concatenate([rng.choice(v, size=len(v), replace=True) for v in by_stratum.values()])
        boots[i] = stat(res) - null_mean
    a = (1 - ci) / 2
    lo, hi = np.nanquantile(boots, [a, 1 - a]) if n_boot else (np.nan, np.nan)
    effect = observed - null_mean
    return PermutationResult(
        test="matched_one_set", observed=float(observed), null_mean=null_mean, null_sd=null_sd,
        effect=float(effect), effect_z=float(effect / null_sd) if null_sd > 0 else float("nan"),
        ci_low=float(lo), ci_high=float(hi), p_value=p, alternative=alternative, n_set=len(sg),
        n_set_b=None, n_dropped=n_in - len(sg), n_background=len(bg), n_strata=len(pools),
        matched_on=_strata_name(covariate), n_perm=n_perm, n_boot=n_boot, seed=seed)


# --------------------------------------------------------------------------- two-set test


def two_set_permutation_test(set_a: Sequence[str], set_b: Sequence[str], statistic: Statistic,
                             covariate: pd.Series | pd.DataFrame | None = None, n_bins: int = 10,
                             n_perm: int = 10_000, n_boot: int = 2_000, alternative: str = "two-sided",
                             ci: float = 0.95, seed: int = 0,
                             background: Sequence[str] | None = None) -> PermutationResult:
    """Test stat(A) - stat(B) by permuting set labels within covariate strata.

    Strata are computed over A ∪ B (or over ``background`` if given, so bins match a
    one-set analysis). Genes present in both sets are not allowed. Strata that contain only
    A or only B genes contribute no permutation variability; they are kept (counts fixed).
    CI: bootstrap of A and B separately (within strata).
    """
    if alternative not in ALTERNATIVES:
        raise ValueError(f"alternative must be one of {ALTERNATIVES}")
    rng = np.random.default_rng(seed)
    stat, values = _as_callable(statistic)
    a_in = pd.unique(np.asarray(list(set_a)))
    b_in = pd.unique(np.asarray(list(set_b)))
    if len(np.intersect1d(a_in, b_in)):
        raise ValueError("set_a and set_b must be disjoint")
    universe = pd.Index(pd.unique(np.concatenate([a_in, b_in]))) if background is None \
        else pd.Index(pd.unique(np.asarray(list(background))))
    strata = make_strata(covariate, universe, n_bins)
    ga = _usable(a_in, universe, strata, values)
    gb = _usable(b_in, universe, strata, values)
    if len(ga) == 0 or len(gb) == 0:
        raise ValueError("a set has no usable genes")
    pooled = np.concatenate([ga, gb])
    p_strata = strata.reindex(pooled).to_numpy()
    is_a = np.r_[np.ones(len(ga), bool), np.zeros(len(gb), bool)]
    groups = [np.flatnonzero(p_strata == s) for s in pd.unique(p_strata)]

    observed = stat(ga) - stat(gb)
    if values is not None:
        v = values.reindex(pooled).to_numpy(dtype=float)

        def diff(mask: np.ndarray) -> float:
            return float(v[mask].mean() - v[~mask].mean())
    else:
        def diff(mask: np.ndarray) -> float:
            return stat(pooled[mask]) - stat(pooled[~mask])
    null = np.empty(n_perm)
    lab = is_a.copy()
    for i in range(n_perm):
        for idx in groups:
            lab[idx] = rng.permutation(is_a[idx])
        null[i] = diff(lab)
    null_mean = float(np.nanmean(null))
    null_sd = float(np.nanstd(null, ddof=1))
    # under exchangeability the null is centred at 0 for symmetric statistics; use the
    # empirical centre so the two-sided test is valid for asymmetric statistics too
    p = _p_value(null, observed, null_mean, alternative)

    sa = strata.reindex(ga).to_numpy()
    sb = strata.reindex(gb).to_numpy()
    ga_by = [ga[sa == s] for s in pd.unique(sa)]
    gb_by = [gb[sb == s] for s in pd.unique(sb)]
    boots = np.empty(n_boot)
    for i in range(n_boot):
        ra = np.concatenate([rng.choice(v, size=len(v), replace=True) for v in ga_by])
        rb = np.concatenate([rng.choice(v, size=len(v), replace=True) for v in gb_by])
        boots[i] = stat(ra) - stat(rb)
    q = (1 - ci) / 2
    lo, hi = np.nanquantile(boots, [q, 1 - q]) if n_boot else (np.nan, np.nan)
    return PermutationResult(
        test="two_set_stratified", observed=float(observed), null_mean=null_mean, null_sd=null_sd,
        effect=float(observed), effect_z=float((observed - null_mean) / null_sd) if null_sd > 0 else float("nan"),
        ci_low=float(lo), ci_high=float(hi), p_value=p, alternative=alternative, n_set=len(ga),
        n_set_b=len(gb), n_dropped=(len(a_in) - len(ga)) + (len(b_in) - len(gb)),
        n_background=len(universe), n_strata=len(groups), matched_on=_strata_name(covariate),
        n_perm=n_perm, n_boot=n_boot, seed=seed)
