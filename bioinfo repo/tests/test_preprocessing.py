"""Tests for preprocessing and QC (SYNTHETIC data only)."""

import gzip

import numpy as np
import pandas as pd
import pytest

from drugresponse_omics.preprocessing import (
    ctrp_auc,
    filter_expression_genes,
    gene_annotation,
    gpl_probe_map,
    normalised_auc,
)
from drugresponse_omics.quality_control import expression_sample_qc, metric_concordance


def test_normalised_auc_flat_and_restricted():
    x = np.linspace(-3, 1, 9)
    assert normalised_auc(x, np.ones(9)) == pytest.approx(1.0)
    y = np.where(x < -1, 1.0, 0.0)
    assert normalised_auc(x, y, lo=-3, hi=-1.5) == pytest.approx(1.0)
    assert np.isnan(normalised_auc(x, y, lo=0.6, hi=1))   # < 3 points left


def test_ctrp_auc_direction_and_replicates():
    doses = np.linspace(-2, 1, 8)
    rows = []
    for line, ic in (("SYNA", -1.5), ("SYNB", 0.5)):            # SYNB more resistant
        for rep in (1, 2):
            for d in doses:
                rows.append({"cell_line": line, "drug": "syndrug", "replicate": rep, "dose": d,
                             "response": 1 / (1 + 10 ** (d - ic))})
    out = ctrp_auc(pd.DataFrame(rows), "syndrug", {"SYNA": "M1", "SYNB": "M2"},
                   {"M1", "M2"}, (-2, 0), min_doses=8).set_index("model_id")
    assert out.loc["M2", "auc_full"] > out.loc["M1", "auc_full"]
    assert out.loc["M1", "replicate_spearman"] == pytest.approx(1.0)
    assert out.loc["M1", "n_doses_in_shared_range"] == 5   # -2.00 .. -0.29


def test_filter_expression_genes_steps():
    expr = pd.DataFrame({"E1": [1.0, 2.0], "E2": [3.0, np.nan], "E3": [5.0, 5.0],
                         "E4": [0.1, 0.2], "E5": [9.0, 9.0]}, index=["M1", "M2"])
    ann = gene_annotation(pd.DataFrame({
        "ensembl_gene_id": ["E1", "E2", "E3", "E4", "E5"],
        "hgnc_symbol": ["G1", "G2", "G3", "G1", "G5"],
        "hgnc_id": ["h1", "h2", "h3", "h4", "h5"], "entrez_id": [1, 2, 3, 4, 5],
        "refseq_id": ["NM_1", "NM_2", "NR_3", "NM_4", "NM_5"]}))
    out, steps = filter_expression_genes(expr, ann)
    assert steps["protein_coding_proxy"] == 4          # E3 is NR_ (non-coding)
    assert steps["complete_in_all_models"] == 3        # E2 has a missing value
    assert list(out.columns) == ["E1", "E5"]           # E4 duplicate symbol, lower mean


def test_gpl_probe_map(tmp_path):
    text = ("#header\n!platform_table_begin\nID\tGene symbol\tGene ID\tOther\n"
            "p1\tSYNG1\t1\tx\np2\tSYNG2///SYNG3\t2///3\tx\np3\t\t\tx\n!platform_table_end\n")
    path = tmp_path / "x.annot.gz"
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    pm = gpl_probe_map(path).set_index("probe_id")
    assert pm["usable"].to_dict() == {"p1": True, "p2": False, "p3": False}


def test_expression_qc_flags_outlier():
    rng = np.random.default_rng(1)
    base = rng.normal(5, 2, 300)
    expr = pd.DataFrame([base + rng.normal(0, 0.3, 300) for _ in range(12)],
                        index=[f"M{i}" for i in range(12)])
    expr.loc["M11"] = rng.normal(5, 2, 300)               # unrelated profile
    qc = expression_sample_qc(expr)
    assert bool(qc.loc["M11", "qc_flag"]) is True
    assert qc["qc_flag"].sum() == 1


def test_metric_concordance():
    a = pd.Series([1, 2, 3, 4, 5], index=list("abcde"), dtype=float)
    assert metric_concordance(a, a * 2)["spearman_rho"] == pytest.approx(1.0)
