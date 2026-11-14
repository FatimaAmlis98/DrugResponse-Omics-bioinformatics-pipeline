import numpy as np
import pandas as pd
import pytest
from statsmodels.stats.multitest import multipletests

from drug_memory_atlas.statistics.bootstrap import replicate_bootstrap_ci
from drug_memory_atlas.statistics.multiple_testing import bh_adjust, bh_by_family


def test_bh_matches_statsmodels():
    rng = np.random.default_rng(1)
    p = rng.uniform(size=200) ** 3
    expected = multipletests(p, method="fdr_bh")[1]
    np.testing.assert_allclose(bh_adjust(p), expected)


def test_bh_keeps_nan_and_excludes_from_m():
    p = np.array([0.01, np.nan, 0.04])
    out = bh_adjust(p)
    assert np.isnan(out[1])
    np.testing.assert_allclose(out[[0, 2]], multipletests([0.01, 0.04], method="fdr_bh")[1])


def test_bh_rejects_invalid_pvalues():
    with pytest.raises(ValueError):
        bh_adjust([0.5, 1.2])


def test_bh_by_family_separates_families():
    df = pd.DataFrame({"study": ["a", "a", "b", "b"], "p": [0.01, 0.02, 0.01, 0.9]})
    out = bh_by_family(df, "p", ["study"])
    np.testing.assert_allclose(out.loc[out.study == "a", "padj"], [0.02, 0.02])
    assert set(out.testing_family) == {"a", "b"}


def test_bh_by_family_requires_named_family():
    with pytest.raises(ValueError):
        bh_by_family(pd.DataFrame({"p": [0.1]}), "p", [])


def test_bootstrap_refuses_single_replicate():
    groups = {"treated": np.array([[1.0, 2.0]]), "control": np.array([[0.0, 0.0], [0.1, 0.0]])}
    with pytest.raises(ValueError, match="replicate"):
        replicate_bootstrap_ci(groups, lambda g: g["treated"].mean() - g["control"].mean())


def test_bootstrap_ci_contains_point_and_is_reproducible():
    rng = np.random.default_rng(0)
    groups = {"t": rng.normal(2, 1, size=(4, 10)), "c": rng.normal(0, 1, size=(4, 10))}

    def stat(g):
        return g["t"].mean() - g["c"].mean()

    a = replicate_bootstrap_ci(groups, stat, n_boot=500, seed=3)
    b = replicate_bootstrap_ci(groups, stat, n_boot=500, seed=3)
    assert a == b
    point, lo, hi = a
    assert lo <= point <= hi


def test_split_baseline_concordance_removes_shared_noise():
    from drug_memory_atlas.analysis.lineage import split_baseline_concordance

    rng = np.random.default_rng(5)
    size = rng.lognormal(1.8, 0.4, 300)  # true clone size; fates under A and B independent
    n1 = rng.poisson(size)  # observed round-1 count, shared by both enrichments
    n_a = rng.poisson(size * rng.lognormal(0, 0.3, 300))
    n_b = rng.poisson(size * rng.lognormal(0, 0.3, 300))
    res = split_baseline_concordance(n1, n_a, n_b, np.random.default_rng(1), n_splits=100)
    assert res["rho_naive_shared_baseline"] > 0.25  # spurious positive correlation
    assert abs(res["rho_split"]) < 0.1  # removed when baselines are independent halves
    fit = rng.lognormal(0, 0.8, 300)  # shared fitness: real concordance must survive
    n_a2 = rng.poisson(size * fit * rng.lognormal(0, 0.3, 300))
    n_b2 = rng.poisson(size * fit * rng.lognormal(0, 0.3, 300))
    assert split_baseline_concordance(n1, n_a2, n_b2, np.random.default_rng(2), n_splits=100)["rho_split"] > 0.4
