"""Statistical primitives checked against scipy / statsmodels (SYNTHETIC data only)."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.multitest import multipletests

from drugresponse_omics.statistics import (
    bh_fdr,
    mannwhitney_many,
    partial_spearman_many,
    spearman_many,
)


def _data(n=40, g=30, seed=0):
    rng = np.random.default_rng(seed)
    X = pd.DataFrame(rng.normal(size=(n, g)), index=[f"M{i}" for i in range(n)],
                     columns=[f"SYNG{j}" for j in range(g)])
    y = pd.Series(X["SYNG0"] * 2 + rng.normal(size=n), index=X.index)
    return X, y


def test_bh_matches_statsmodels():
    p = np.random.default_rng(1).uniform(size=200) ** 3
    np.testing.assert_allclose(bh_fdr(p), multipletests(p, method="fdr_bh")[1])
    out = bh_fdr(np.array([0.01, np.nan, 0.04]))
    assert np.isnan(out[1]) and out[0] == pytest.approx(0.02)


def test_spearman_matches_scipy():
    X, y = _data()
    res = spearman_many(X, y)
    for g in ("SYNG0", "SYNG5"):
        r = stats.spearmanr(X[g], y)
        assert res.loc[g, "rho"] == pytest.approx(r.statistic, abs=1e-12)
        assert res.loc[g, "p_value"] == pytest.approx(r.pvalue, rel=1e-6)
    assert (res["ci_low"] <= res["rho"]).all() and (res["rho"] <= res["ci_high"]).all()
    assert res.loc["SYNG0", "rho"] > 0.6


def test_spearman_rejects_missing():
    X, y = _data()
    X.iloc[0, 0] = np.nan
    with pytest.raises(ValueError):
        spearman_many(X, y)


def test_partial_spearman_removes_confounding():
    rng = np.random.default_rng(2)
    grp = pd.Series(np.repeat([0, 1], 30), index=[f"M{i}" for i in range(60)])
    X = pd.DataFrame({"SYNC": grp * 3 + rng.normal(size=60) * 0.3}, index=grp.index)
    y = pd.Series(grp * 3 + rng.normal(size=60) * 0.3, index=grp.index)
    assert spearman_many(X, y).loc["SYNC", "rho"] > 0.6      # confounded
    assert abs(partial_spearman_many(X, y, grp).loc["SYNC", "partial_rho"]) < 0.35


def test_mannwhitney_matches_scipy():
    X, _ = _data()
    a, b = X.index[:15], X.index[25:]
    res = mannwhitney_many(X, a, b)
    r = stats.mannwhitneyu(X.loc[a, "SYNG3"], X.loc[b, "SYNG3"])
    assert res.loc["SYNG3", "p_value"] == pytest.approx(r.pvalue)


def test_spearman_matrix_matches_spearman_many():
    from drugresponse_omics.statistics import spearman_matrix

    X, y = _data()
    fast = spearman_matrix(X.to_numpy(), np.column_stack([y, -y]))
    slow = spearman_many(X, y)["rho"].to_numpy()
    np.testing.assert_allclose(fast[:, 0], slow, atol=1e-12)
    np.testing.assert_allclose(fast[:, 1], -slow, atol=1e-12)
