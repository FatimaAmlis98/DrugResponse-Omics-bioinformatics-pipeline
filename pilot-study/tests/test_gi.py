import numpy as np
import pandas as pd
import pytest

from stressnet import gi


@pytest.fixture
def pairs():
    # gene_a, gene_b, eps, p  (strain-level rows; B-C measured twice, A-A is a self pair)
    return pd.DataFrame(
        [("A", "B", -0.20, 0.001), ("A", "C", -0.09, 0.01), ("A", "D", 0.10, 0.01),
         ("B", "C", -0.30, 0.20), ("C", "B", -0.10, 0.001), ("A", "A", -0.5, 0.0001),
         ("D", "E", 0.20, 0.001), ("B", "E", 0.0, 0.9)],
        columns=["gene_a", "gene_b", "eps", "p"])


def test_negative_positive_separate_and_thresholds_are_parameters(pairs):
    neg = gi.gi_degree(pairs, "negative", 0.08, 0.05)
    assert neg.loc["A", "degree"] == 2          # B and C
    assert neg.loc["B", "degree"] == 2          # A and C (C-B passes)
    neg_strict = gi.gi_degree(pairs, "negative", 0.12, 0.05)
    assert neg_strict.loc["A", "degree"] == 1   # only B
    pos = gi.gi_degree(pairs, "positive", 0.08, 0.05)
    assert pos.loc["A", "degree"] == 1 and pos.loc["E", "degree"] == 1
    assert gi.gi_degree(pairs, "positive", 0.15, 0.05).loc["A", "degree"] == 0
    assert gi.gi_degree(pairs, "negative", 0.08, 0.0001).loc["A", "degree"] == 0


def test_self_pairs_excluded_and_tested_counts(pairs):
    d = gi.gi_degree(pairs, "negative", 0.08, 0.05)
    assert d.loc["A", "n_tested"] == 3          # B, C, D (not A itself)
    assert d.loc["B", "n_tested"] == 3          # A, C, E (B-C counted once)
    assert d.loc["A", "degree_frac"] == pytest.approx(2 / 3)


def test_collapse_best_p(pairs):
    # B-C: best p is 0.001 with eps -0.10 -> significant at 0.08, not at 0.12
    assert gi.gi_degree(pairs, "negative", 0.08, 0.05, collapse="best_p").loc["B", "degree"] == 2
    any_ = gi.gene_pair_table(pairs, "negative", 0.25, 0.5, collapse="any")
    best = gi.gene_pair_table(pairs, "negative", 0.25, 0.5, collapse="best_p")
    key = lambda t: set(map(frozenset, t.loc[t.significant, ["gene_a", "gene_b"]].to_numpy()))
    assert frozenset({"B", "C"}) in key(any_)          # eps -0.30, p 0.2 passes in 'any'
    assert frozenset({"B", "C"}) not in key(best)      # best-p row has eps -0.10


def test_bad_arguments(pairs):
    with pytest.raises(ValueError):
        gi.gi_degree(pairs, "neg", 0.08, 0.05)
    with pytest.raises(ValueError):
        gi.gi_degree(pairs, "negative", -0.08, 0.05)
    with pytest.raises(ValueError):
        gi.gi_degree(pairs, "negative", 0.08, 0.05, collapse="mean")


def test_partner_process_diversity():
    edges = pd.DataFrame({"gene_a": ["A", "A", "A", "B"], "gene_b": ["B", "C", "D", "C"]})
    terms = pd.DataFrame({"orf": ["B", "C", "C", "D"], "term": ["t1", "t1", "t2", "t3"]})
    out = gi.partner_process_diversity(edges, terms)
    assert out.loc["A", "n_partners"] == 3
    assert out.loc["A", "pleiotropy_n_terms"] == 3
    # counts t1:2, t2:1, t3:1 -> exp(H)
    q = np.array([2, 1, 1]) / 4
    assert out.loc["A", "pleiotropy_eff_terms"] == pytest.approx(np.exp(-(q * np.log(q)).sum()))
    assert out.loc["D", "pleiotropy_n_terms"] == 0     # partner A has no terms


def test_collapse_similarity_averages_alleles():
    m = np.array([[np.nan, 0.2, 0.4], [0.2, np.nan, 0.6], [0.4, 0.6, np.nan]])
    out = gi.collapse_similarity(m, ["X", "Y", "Y"], ["X", "Y", "Y"])
    assert out.loc["X", "Y"] == pytest.approx(0.3)
    assert np.isnan(out.loc["Y", "Y"])


def test_within_set_similarity_handles_duplicates_and_missing():
    g = ["A", "B", "C"]
    s = pd.DataFrame([[np.nan, 0.1, 0.3], [0.1, np.nan, np.nan], [0.3, np.nan, np.nan]], index=g, columns=g)
    assert gi.within_set_similarity(s, ["A", "B", "C"]) == pytest.approx(0.2)
    assert gi.within_set_similarity(s, ["A", "A", "B"]) == pytest.approx(0.1)  # A-A pairs ignored
    assert gi.within_set_similarity(s, ["A", "Z"]) != gi.within_set_similarity(s, ["A", "Z"])  # NaN
    ms = gi.mean_similarity_to_set(s, {"B", "C"})
    assert ms["A"] == pytest.approx(0.2)
    assert gi.similarity_degree(s, 0.2)["A"] == 1
