import numpy as np
import pytest

from drug_memory_atlas.analysis.persistence import (
    classify_persistence,
    persistence_ratio,
    reversibility_summary,
)


def test_ratio_basic():
    r = persistence_ratio([2.0, -4.0], [1.0, -4.0])
    np.testing.assert_allclose(r, [0.5, 1.0])


def test_ratio_not_estimable_for_small_or_noisy_treatment_effect():
    r = persistence_ratio([0.1, 2.0, 2.0], [0.1, 1.0, 1.0], se_treat=[0.05, 1.0, 0.2])
    assert np.isnan(r[0])  # |beta_treat| below 1
    assert np.isnan(r[1])  # z = 2 < 3
    assert r[2] == pytest.approx(0.5)


def test_ratio_zero_treatment_effect_is_nan_not_inf():
    r = persistence_ratio([0.0], [1.0], min_abs_treat=0.0)
    assert np.isnan(r[0])


def test_ratio_shape_mismatch():
    with pytest.raises(ValueError):
        persistence_ratio([1.0, 2.0], [1.0])


def test_missing_withdrawal_effect_gives_nan():
    r = persistence_ratio([2.0], [np.nan])
    assert np.isnan(r[0])


def test_classification_including_opposite_direction():
    labels = classify_persistence([np.nan, -0.4, 0.1, 0.3, 0.8])
    assert list(labels) == ["not_estimable", "opposite_direction", "reversed", "partial", "persistent"]


def test_classification_rejects_bad_thresholds():
    with pytest.raises(ValueError):
        classify_persistence([0.5], persistent_at=0.2, reversed_below=0.5)


def test_reversibility_full_recovery_and_full_persistence():
    bt = np.array([2.0, -1.0, 3.0])
    rec = reversibility_summary(bt, np.zeros(3))
    assert rec["residual_fraction"] == 0 and rec["projection"] == 0 and np.isnan(rec["cosine"])
    same = reversibility_summary(bt, bt)
    assert same["residual_fraction"] == pytest.approx(1) and same["projection"] == pytest.approx(1)


def test_high_cosine_is_not_full_recovery():
    bt = np.array([2.0, -1.0, 3.0])
    half = reversibility_summary(bt, bt / 2)
    assert half["cosine"] == pytest.approx(1.0)
    assert half["projection"] == pytest.approx(0.5)


def test_reversibility_requires_effects():
    with pytest.raises(ValueError):
        reversibility_summary([0.0, 0.0], [1.0, 1.0])
