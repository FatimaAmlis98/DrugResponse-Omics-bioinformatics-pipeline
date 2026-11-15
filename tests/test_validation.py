"""Replication metrics on SYNTHETIC data."""

import numpy as np
import pandas as pd
import pytest

from drugresponse_omics.validation import (
    replicate_level,
    sign_concordance,
    signature_score,
)


def test_sign_concordance_binomial():
    d = pd.Series([1.0, -1, 1, 1, -1, 1, 1, 1, 1, 1])
    r = pd.Series([0.5, -0.2, 0.1, 0.3, -0.4, 0.2, 0.1, 0.6, 0.2, 0.3])
    out = sign_concordance(d, r)
    assert out["n_concordant"] == 10 and out["binom_p_one_sided"] == pytest.approx(0.5 ** 10)


def test_signature_score_direction():
    rng = np.random.default_rng(0)
    X = pd.DataFrame(rng.normal(size=(20, 3)), columns=["UP", "DN", "OTHER"])
    sig = pd.DataFrame({"ensembl_gene_id": ["UP", "DN", "ABSENT"],
                        "direction": ["resistance", "sensitivity", "resistance"]})
    s = signature_score(X, sig)
    zu = (X["UP"] - X["UP"].mean()) / X["UP"].std(ddof=0)
    zd = (X["DN"] - X["DN"].mean()) / X["DN"].std(ddof=0)
    np.testing.assert_allclose(s, zu - zd)


def test_replicate_level_planted():
    rng = np.random.default_rng(1)
    n, g = 30, 200
    X = pd.DataFrame(rng.normal(size=(n, g)), columns=[f"G{j}" for j in range(g)])
    y = pd.Series(X["G0"] - X["G1"] + rng.normal(0, 0.5, n))
    disc = pd.Series(rng.normal(0, 0.1, g), index=X.columns)
    disc["G0"], disc["G1"] = 0.6, -0.6
    rep, m = replicate_level(disc, pd.Index(["G0", "G1"]), X, y)
    assert m["supported_n_concordant"] == 2
    assert bool(rep.loc["G0", "sign_concordant"]) and rep.loc["G0", "fdr"] < 0.05
