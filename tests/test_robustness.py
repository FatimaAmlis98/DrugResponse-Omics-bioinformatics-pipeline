"""Robustness primitives on SYNTHETIC data, including validation of the stability score."""

import numpy as np
import pytest

from drugresponse_omics.robustness import (
    discovery_effect,
    effect_agreement,
    h1_bootstrap,
    h1_matched_universe,
    jaccard,
    permutation_null_stability,
    stability_scores,
)


def _data(n=45, p=200, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p))
    y = X[:, 0] * 1.5 - X[:, 1] * 1.5 + rng.normal(size=n)
    Y = np.column_stack([y, y + rng.normal(0, 0.3, n)])
    return X, Y, rng


def test_stability_score_behaviour():
    X, Y, rng = _data()
    score, sign = stability_scores(X, Y, 300, rng)
    assert score[0] > 0.9 and score[1] > 0.9          # planted features stable
    assert sign[0] > 0.99
    # Null features are NOT ~0.25 (bootstrap is centred on the observed data);
    # the permutation null reproduces their distribution and excludes planted features.
    null = permutation_null_stability(X, Y, rng, n_perm=3, n_boot=150)
    q95 = np.percentile(null, 95)
    assert abs(np.median(score[2:]) - np.median(null)) < 0.08
    assert score[0] > q95 and score[1] > q95
    assert np.mean(score[2:] > q95) < 0.15


def test_effect_agreement_and_jaccard():
    a = np.arange(10.0)
    assert effect_agreement(a, a * 2) == pytest.approx(1.0)
    assert jaccard({1, 2}, {2, 3}) == 1 / 3


def test_h1_bootstrap_shapes_and_signal():
    X, Y, rng = _data()
    ids = [f"M{i}" for i in range(45)]
    Xp = np.column_stack([X[:, :2].mean(1), X[:, 2:4].mean(1), X[:, 4:6].mean(1),
                          X[:, 6:8].mean(1)])
    out = h1_bootstrap(X, Xp, Y, X, Xp, Y[:, [0]], ids, ids, 50, rng)
    assert out.shape == (50, 3) and np.isfinite(out).all()
    assert np.nanmedian(out[:, 0]) > 0.2              # same data: gene effects agree
    np.testing.assert_allclose(out[:, 2], out[:, 1] - out[:, 0])
    assert discovery_effect(X, Y)[0] > 0.5


def test_h1_matched_universe_reports_delta_and_ci():
    X, Y, rng = _data()
    ids = [f"M{i}" for i in range(45)]
    Xp = np.column_stack([X[:, 2 * k:2 * k + 2].mean(1) for k in range(20)])
    res = h1_matched_universe(X, Xp, Y, X, Xp, Y[:, [0]], ids, ids, 60, rng)
    assert res["n_genes"] == X.shape[1] and res["n_boot"] == 60
    assert res["delta"] == pytest.approx(res["r_pathway_hallmark"] - res["r_gene"])
    assert res["delta_ci_low"] <= res["delta_ci_high"]
    assert 0.0 <= res["boot_frac_delta_gt0"] <= 1.0
