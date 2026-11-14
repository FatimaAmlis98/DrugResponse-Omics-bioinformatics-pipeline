"""The most important tests in the suite: the permutation routines must return calibrated
(uniform) p-values when there is no true effect, including when the gene sets are biased
on a confounding covariate that the test matches on. If these fail, no result from the
study can be trusted.

All data here are synthetic random draws made only to test the statistics; they never
enter data/processed or results/.
"""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import kstest

from stressnet.stats import make_strata, matched_permutation_test, two_set_permutation_test

N_GENES = 2000
N_SETS = 300
SET_SIZE = 60
N_PERM = 400


def _universe(seed=1):
    rng = np.random.default_rng(seed)
    genes = pd.Index([f"G{i:05d}" for i in range(N_GENES)])
    # a degree-like covariate (heavy tailed) and a gene-level value that depends on it
    cov = pd.Series(rng.lognormal(mean=4, sigma=1, size=N_GENES), index=genes, name="degree")
    ess = pd.Series(rng.random(N_GENES) < 0.2, index=genes, name="essential")
    value = pd.Series(np.log(cov) + 2.0 * ess + rng.normal(0, 1, N_GENES), index=genes)
    return genes, cov, ess, value, rng


def _fpr_bounds(n, alpha=0.05):
    # 99.9% binomial interval for the rejection count under a calibrated test
    from scipy.stats import binom
    return binom.ppf(0.0005, n, alpha) / n, binom.ppf(0.9995, n, alpha) / n


def _check_uniform(ps):
    ps = np.asarray(ps)
    lo, hi = _fpr_bounds(len(ps))
    fpr = np.mean(ps <= 0.05)
    ks = kstest(ps, "uniform").pvalue
    return fpr, lo, hi, ks


def test_matched_one_set_null_random_sets():
    """Random sets drawn uniformly from the background -> uniform p-values."""
    genes, cov, ess, value, rng = _universe()
    ps = []
    for i in range(N_SETS):
        s = rng.choice(genes, SET_SIZE, replace=False)
        r = matched_permutation_test(s, genes, value, covariate=cov, n_perm=N_PERM, n_boot=0, seed=i)
        ps.append(r.p_value)
    fpr, lo, hi, ks = _check_uniform(ps)
    assert lo <= fpr <= hi, f"false-positive rate {fpr:.3f} outside [{lo:.3f}, {hi:.3f}]"
    assert ks > 0.001, f"p-values not uniform (KS p={ks:.2g})"


def test_matched_one_set_null_with_confounded_sets():
    """Sets are biased toward essential genes (value depends on essentiality, no set effect).
    Matching on essentiality must give a calibrated test; not matching must not."""
    genes, cov, ess, value, rng = _universe(2)
    w = np.where(ess.to_numpy(), 5.0, 1.0)
    w = w / w.sum()
    matched, unmatched = [], []
    for i in range(N_SETS):
        s = rng.choice(genes, SET_SIZE, replace=False, p=w)
        matched.append(matched_permutation_test(s, genes, value, covariate=ess, n_perm=N_PERM,
                                                n_boot=0, seed=i).p_value)
        if i < 60:
            unmatched.append(matched_permutation_test(s, genes, value, covariate=None, n_perm=N_PERM,
                                                      n_boot=0, seed=i).p_value)
    fpr, lo, hi, ks = _check_uniform(matched)
    assert lo <= fpr <= hi, f"matched FPR {fpr:.3f} outside [{lo:.3f}, {hi:.3f}]"
    assert ks > 0.001
    assert np.mean(np.asarray(unmatched) <= 0.05) > 0.5, "confounding not detected without matching"


def test_two_set_null_random_split():
    genes, cov, ess, value, rng = _universe(3)
    ps = []
    for i in range(N_SETS):
        pick = rng.choice(genes, 2 * SET_SIZE, replace=False)
        r = two_set_permutation_test(pick[:SET_SIZE], pick[SET_SIZE:], value, covariate=cov,
                                     n_perm=N_PERM, n_boot=0, seed=i)
        ps.append(r.p_value)
    fpr, lo, hi, ks = _check_uniform(ps)
    assert lo <= fpr <= hi, f"FPR {fpr:.3f} outside [{lo:.3f}, {hi:.3f}]"
    assert ks > 0.001


def test_two_set_null_with_confounded_sets():
    """A is enriched for essential genes, B is not; matching on essentiality removes the
    spurious difference."""
    genes, cov, ess, value, rng = _universe(4)
    e, ne = genes[ess.to_numpy()], genes[~ess.to_numpy()]
    ps, raw = [], []
    for i in range(N_SETS):
        a = np.r_[rng.choice(e, 30, replace=False), rng.choice(ne, 30, replace=False)]
        rest_e = np.setdiff1d(e, a)
        rest_ne = np.setdiff1d(ne, a)
        b = np.r_[rng.choice(rest_e, 6, replace=False), rng.choice(rest_ne, 54, replace=False)]
        ps.append(two_set_permutation_test(a, b, value, covariate=ess, n_perm=N_PERM, n_boot=0, seed=i).p_value)
        if i < 60:
            raw.append(two_set_permutation_test(a, b, value, covariate=None, n_perm=N_PERM, n_boot=0,
                                                seed=i).p_value)
    fpr, lo, hi, ks = _check_uniform(ps)
    assert lo <= fpr <= hi, f"FPR {fpr:.3f} outside [{lo:.3f}, {hi:.3f}]"
    assert ks > 0.001
    assert np.mean(np.asarray(raw) <= 0.05) > 0.5


def test_null_with_callable_statistic():
    """Calibration also holds for a set-level statistic (mean pairwise similarity)."""
    rng = np.random.default_rng(5)
    n = 600
    genes = pd.Index([f"G{i}" for i in range(n)])
    x = rng.normal(size=(n, 30))
    sim = np.corrcoef(x)
    np.fill_diagonal(sim, np.nan)
    sim = pd.DataFrame(sim, index=genes, columns=genes)
    from stressnet.gi import within_set_similarity

    def stat(g):
        return within_set_similarity(sim, g)

    ps = []
    for i in range(150):
        s = rng.choice(genes, 30, replace=False)
        ps.append(matched_permutation_test(s, genes, stat, n_perm=200, n_boot=0, seed=i).p_value)
    fpr, lo, hi, ks = _check_uniform(ps)
    assert lo <= fpr <= hi
    assert ks > 0.001


# --------------------------------------------------------------------- behaviour checks


def test_detects_true_shift_and_ci_covers_it():
    genes, cov, ess, value, rng = _universe(6)
    s = rng.choice(genes, SET_SIZE, replace=False)
    shifted = value.copy()
    shifted[s] += 1.0
    r = matched_permutation_test(s, genes, shifted, covariate=cov, n_perm=2000, n_boot=1000, seed=0)
    assert r.p_value < 0.001
    assert r.effect > 0
    assert r.ci_low < 1.0 < r.ci_high + 0.3  # true shift ~1 (null mean includes the shifted set)
    assert r.ci_low > 0


def test_null_sets_preserve_size_and_strata():
    genes, cov, ess, value, rng = _universe(7)
    s = rng.choice(genes, SET_SIZE, replace=False)
    strata = make_strata(cov, genes, n_bins=10)
    target = strata.reindex(s).value_counts().sort_index()
    seen = []

    def stat(g):
        seen.append(strata.reindex(g).value_counts().sort_index())
        assert len(g) == SET_SIZE
        return 0.0

    matched_permutation_test(s, genes, stat, covariate=cov, n_perm=50, n_boot=0, seed=1)
    for vc in seen:
        pd.testing.assert_series_equal(vc, target, check_names=False)


def test_seed_reproducible_and_p_never_zero():
    genes, cov, ess, value, rng = _universe(8)
    s = genes[:SET_SIZE]
    a = matched_permutation_test(s, genes, value + (value.index.isin(s) * 10), covariate=cov,
                                 n_perm=100, n_boot=20, seed=42)
    b = matched_permutation_test(s, genes, value + (value.index.isin(s) * 10), covariate=cov,
                                 n_perm=100, n_boot=20, seed=42)
    assert a.as_dict() == b.as_dict()
    assert a.p_value == pytest.approx(1 / 101)


def test_two_set_rejects_overlap():
    with pytest.raises(ValueError):
        two_set_permutation_test(["a", "b"], ["b", "c"], pd.Series({"a": 1, "b": 2, "c": 3}))


def test_matched_null_with_continuous_confounder():
    """Sets biased toward high-degree genes; value depends continuously on degree. Matching
    on degree deciles must keep the false-positive rate calibrated."""
    genes, cov, ess, value, rng = _universe(9)
    w = np.log(cov.to_numpy())
    w = (w - w.min()) ** 2
    w = w / w.sum()
    ps = []
    for i in range(N_SETS):
        s = rng.choice(genes, SET_SIZE, replace=False, p=w)
        ps.append(matched_permutation_test(s, genes, value, covariate=cov, n_bins=10, n_perm=N_PERM,
                                           n_boot=0, seed=i).p_value)
    fpr, lo, hi, ks = _check_uniform(ps)
    assert lo <= fpr <= hi, f"matched FPR {fpr:.3f} outside [{lo:.3f}, {hi:.3f}]"
    assert ks > 0.001, f"KS p={ks:.2g}"
