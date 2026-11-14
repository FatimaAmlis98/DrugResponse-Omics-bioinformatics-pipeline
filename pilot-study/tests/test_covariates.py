import numpy as np
import pandas as pd
import pytest

from stressnet.covariates import cliffs_delta, compare_covariates


def test_compare_covariates():
    idx = [f"g{i}" for i in range(40)]
    cov = pd.DataFrame({"essential": [True] * 15 + [False] * 25,
                        "abundance": np.arange(40, dtype=float)}, index=idx)
    cov.loc["g39", "abundance"] = np.nan
    a, b = idx[:20], idx[20:]
    out = compare_covariates(cov, a, b, label_a="basal", label_b="acq").set_index("covariate")
    assert out.loc["essential", "test"] == "fisher_exact"
    assert out.loc["essential", "value_a"] == pytest.approx(0.75)
    assert out.loc["essential", "value_b"] == 0
    assert out.loc["abundance", "test"] == "mann_whitney_u"
    assert out.loc["abundance", "n_b"] == 19
    assert out.loc["abundance", "effect"] == pytest.approx(-1.0)
    assert (out["q_value"] >= out["p_value"]).all()


def test_cliffs_delta():
    assert cliffs_delta(np.array([3.0, 4.0]), np.array([1.0, 2.0])) == pytest.approx(1.0)
    assert cliffs_delta(np.array([1.0, 2.0]), np.array([1.0, 2.0])) == pytest.approx(0.0)
