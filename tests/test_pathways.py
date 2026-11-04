import numpy as np
import pandas as pd
import pytest

from drug_memory_atlas.analysis.pathways import classify_pathway_persistence, load_gmt, prerank


def test_load_gmt(tmp_path):
    p = tmp_path / "s.gmt"
    p.write_text("SET_A\tdesc\tG1\tG2\tG3\nSET_B\turl\tG4\t\n")
    sets = load_gmt(p)
    assert sets == {"SET_A": ["G1", "G2", "G3"], "SET_B": ["G4"]}
    (tmp_path / "empty.gmt").write_text("")
    with pytest.raises(ValueError):
        load_gmt(tmp_path / "empty.gmt")


def test_classify_pathway_persistence():
    treat = pd.DataFrame(
        {"nes": [2.0, 2.0, -2.0, 0.5, 0.1], "fdr": [0.01, 0.01, 0.01, 0.5, 0.9]},
        index=["persist", "rev", "opp", "late", "none"],
    )
    wd = pd.DataFrame(
        {"nes": [1.8, 0.2, 2.0, 2.1, 0.0], "fdr": [0.02, 0.6, 0.01, 0.01, 0.9]},
        index=["persist", "rev", "opp", "late", "none"],
    )
    calls = classify_pathway_persistence(treat, wd)["call"].to_dict()
    assert calls == {
        "persist": "persistent",
        "rev": "reversed",
        "opp": "opposite",
        "late": "post_withdrawal_only",
        "none": "none",
    }


def test_prerank_detects_planted_signal():
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(2000)]
    ranking = pd.Series(rng.normal(size=2000), index=genes)
    up = genes[:40]
    ranking[up] += 3.0
    sets = {"UP": up, "RANDOM": list(rng.choice(genes[40:], 40, replace=False))}
    res = prerank(ranking, sets, seed=1, permutations=200)
    assert res.loc["UP", "nes"] > 1.5 and res.loc["UP", "fdr"] < 0.05
    assert res.loc["RANDOM", "fdr"] > 0.05


def test_residualize_removes_expression_trend_keeps_signal():
    from drug_memory_atlas.analysis.pathways import residualize_by_expression

    rng = np.random.default_rng(2)
    n = 3000
    expr = pd.Series(rng.uniform(0, 10, n), index=[f"G{i}" for i in range(n)])
    stat = -0.5 * expr + rng.normal(0, 0.3, n)  # global trend: highly expressed genes go down
    high = expr.sort_values().index[-60:]
    sets = {"HIGH_EXPRESSED": list(high[::2])}  # no specific effect beyond the trend
    real = list(expr.sample(40, random_state=1).index)
    stat[real] += 2.0  # a genuine set-specific increase
    sets["REAL_UP"] = real
    raw = prerank(stat, sets, seed=1, permutations=200)
    assert raw.loc["HIGH_EXPRESSED", "nes"] < -1.5  # artefact present before correction
    adj = prerank(residualize_by_expression(stat, expr), sets, seed=1, permutations=200)
    assert adj.loc["HIGH_EXPRESSED", "fdr"] > 0.05
    assert adj.loc["REAL_UP", "nes"] > 1.5 and adj.loc["REAL_UP", "fdr"] < 0.05
