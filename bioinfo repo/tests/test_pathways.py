"""Pathway scoring on SYNTHETIC data."""

import numpy as np
import pandas as pd

from drugresponse_omics.pathway_analysis import prerank, read_gmt, single_sample_scores


def test_read_gmt(tmp_path):
    p = tmp_path / "x.gmt"
    p.write_text("SETA\tdesc\tG1\tG2\nSETB\tdesc\tG3\n")
    assert read_gmt(p) == {"SETA": ["G1", "G2"], "SETB": ["G3"]}


def test_single_sample_scores_rank_based_and_scale_free():
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(200)]
    X = pd.DataFrame(rng.normal(size=(6, 200)), columns=genes,
                     index=[f"M{i}" for i in range(6)])
    X.loc["M0", genes[:20]] += 10                    # set members top-ranked in M0
    sets = {"UP": genes[:20], "TINY": genes[:3]}
    s = single_sample_scores(X, sets)
    assert list(s.columns) == ["UP"]                 # TINY below min size
    assert s.loc["M0", "UP"] > 0.4
    s2 = single_sample_scores(X * 3 + 7, sets)       # monotone transform: identical
    np.testing.assert_allclose(s.to_numpy(), s2.to_numpy())


def test_prerank_planted():
    rng = np.random.default_rng(1)
    genes = [f"G{i}" for i in range(1500)]
    rnk = pd.Series(rng.normal(size=1500), index=genes)
    rnk[genes[:25]] += 3
    res = prerank(rnk, {"PLANTED": genes[:25], "NULL": genes[500:540]}, seed=1).set_index(
        "pathway")
    assert res.loc["PLANTED", "NES"] > 2 and res.loc["PLANTED", "fdr"] < 0.05
    assert res.loc["NULL", "fdr"] > 0.05
