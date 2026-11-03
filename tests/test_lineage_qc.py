import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from drug_memory_atlas.analysis.lineage import clone_frequencies, decompose_shift, diversity, vector_shares
from drug_memory_atlas.data.loaders import assign_clones
from drug_memory_atlas.preprocessing.qc import flag_low_quality, qc_summary


def _cells(clone_means: dict[str, float], counts: dict[str, int], rng) -> tuple[pd.DataFrame, pd.Series]:
    ids, vals = [], []
    for k, n in counts.items():
        ids += [k] * n
        vals += list(clone_means[k] + rng.normal(0, 0.01, n))
    return pd.DataFrame({"g": vals}), pd.Series(ids, dtype=object)


def test_pure_selection():
    rng = np.random.default_rng(0)
    means = {"A": 0.0, "B": 10.0}
    x0, c0 = _cells(means, {"A": 90, "B": 10}, rng)
    x1, c1 = _cells(means, {"A": 10, "B": 90}, rng)  # same states, B expands
    d = decompose_shift(x0, c0, x1, c1)
    assert d.loc["g", "total"] == pytest.approx(8.0, abs=0.05)
    assert d.loc["g", "selection"] == pytest.approx(8.0, abs=0.05)
    assert abs(d.loc["g", "within_lineage"]) < 0.05


def test_pure_within_lineage():
    rng = np.random.default_rng(1)
    x0, c0 = _cells({"A": 0.0, "B": 1.0}, {"A": 50, "B": 50}, rng)
    x1, c1 = _cells({"A": 3.0, "B": 4.0}, {"A": 50, "B": 50}, rng)  # same composition, all shift +3
    d = decompose_shift(x0, c0, x1, c1)
    assert d.loc["g", "within_lineage"] == pytest.approx(3.0, abs=0.05)
    assert abs(d.loc["g", "selection"]) < 0.05
    shares = vector_shares(d)
    assert shares["within_lineage"] == pytest.approx(1.0, abs=0.02)


def test_identity_and_remainder_for_lost_clone():
    rng = np.random.default_rng(2)
    x0, c0 = _cells({"A": 0.0, "B": 1.0, "C": 5.0}, {"A": 40, "B": 40, "C": 20}, rng)
    x1, c1 = _cells({"A": 0.0, "B": 1.0}, {"A": 50, "B": 50}, rng)  # clone C lost
    d = decompose_shift(x0, c0, x1, c1)
    row = d.loc["g"]
    assert row.selection + row.within_lineage + row.remainder == pytest.approx(row.total)
    assert row.remainder < -0.5  # loss of the high clone C appears in the remainder
    assert row.n_shared_clones == 2


def test_unassigned_cells_excluded_and_no_shared_clones():
    x0 = pd.DataFrame({"g": [1.0, 2.0, 3.0]})
    c0 = pd.Series(["A", "A", None], dtype=object)
    x1 = pd.DataFrame({"g": [5.0, 6.0]})
    c1 = pd.Series(["B", "B"], dtype=object)
    d = decompose_shift(x0, c0, x1, c1, min_cells=1)
    assert d.loc["g", "n_shared_clones"] == 0 and np.isnan(d.loc["g", "selection"])
    assert d.loc["g", "total"] == pytest.approx(5.5 - 1.5)


def test_diversity_and_frequencies():
    f = clone_frequencies(pd.Series(["a", "a", "b", None, "c", "c", "c", "c"], dtype=object))
    assert f.sum() == pytest.approx(1)
    dv = diversity(f)
    assert dv["n_clones"] == 3 and 1 < dv["effective_clones"] < 3
    with pytest.raises(ValueError):
        clone_frequencies(pd.Series([None, None], dtype=object))


def test_assign_clones_rules():
    m = sp.csr_matrix(np.array([[5, 0, 1], [3, 2, 0], [1, 0, 0], [0, 0, 0], [0, 4, 0]]))
    a = assign_clones(m, ["L1", "L2", "L3"], min_umi=2, min_ratio=2.0)
    assert list(a.clone_status) == ["assigned", "ambiguous", "none", "none", "assigned"]
    assert a.clone_id[0] == "L1" and a.clone_id[4] == "L2" and pd.isna(a.clone_id[1])


def test_qc_flags_are_per_sample():
    rng = np.random.default_rng(3)
    # sample s2 is sequenced 10x deeper; a universal threshold would remove all of s1
    obs = pd.DataFrame(
        {
            "sample_id": ["s1"] * 200 + ["s2"] * 200,
            "total_counts": np.r_[rng.lognormal(7, 0.2, 200), rng.lognormal(9.3, 0.2, 200)],
            "n_genes": np.r_[rng.lognormal(6, 0.2, 200), rng.lognormal(7.5, 0.2, 200)],
            "pct_mito": rng.uniform(1, 5, 400),
        }
    )
    obs.loc[0, "pct_mito"] = 60
    obs.loc[1, "total_counts"] = 5
    flags = flag_low_quality(obs)
    assert flags.loc[0, "high_mito"] and flags.loc[1, "low_counts"]
    summ = qc_summary(obs, flags)
    assert (summ.fraction_retained > 0.95).all()
    assert set(flags.attrs["thresholds"].sample_id) == {"s1", "s2"}


def test_downsample_exact_depth_and_drops_shallow_cells():
    from drug_memory_atlas.preprocessing.normalization import downsample_cells

    X = sp.csr_matrix(np.array([[10, 5, 0], [1, 1, 0], [0, 3, 30]]))
    Y, keep = downsample_cells(X, 6, np.random.default_rng(0))
    assert list(keep) == [True, False, True]
    assert (np.asarray(Y.sum(1)).ravel() == 6).all()
    assert (Y.toarray() <= X.toarray()[keep]).all()
    with pytest.raises(ValueError):
        downsample_cells(sp.csr_matrix(np.array([[0.5, 2.0]])), 1, np.random.default_rng(0))


def test_clone_bootstrap_interval_covers_truth():
    from drug_memory_atlas.analysis.lineage import clone_bootstrap_shares

    rng = np.random.default_rng(4)
    means = {k: float(i) for i, k in enumerate("ABCDEFGH")}
    x0, c0 = _cells(means, dict.fromkeys("ABCDEFGH", 20), rng)
    x1, c1 = _cells({k: v + 2 for k, v in means.items()}, dict.fromkeys("ABCDEFGH", 20), rng)
    ci = clone_bootstrap_shares(x0, c0, x1, c1, 100, rng)
    assert ci.loc[0.025, "within_lineage"] <= 1.0 <= ci.loc[0.975, "within_lineage"] + 1e-9
