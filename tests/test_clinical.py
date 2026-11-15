"""Clinical-stage primitives on SYNTHETIC data."""

import gzip
import hashlib
import json

import numpy as np
import pandas as pd
import pytest

from drugresponse_omics.clinical_validation import (
    SignatureLockError,
    evaluate,
    probes_to_genes,
    read_series_expression,
    verify_lock,
)


def test_verify_lock_detects_tampering(tmp_path):
    df = pd.DataFrame({"drug": ["d"], "ensembl_gene_id": ["E1"], "direction": ["resistance"],
                       "hgnc_symbol": ["G1"]})
    df.to_csv(tmp_path / "locked_signatures.csv", index=False)
    digest = hashlib.sha256(df[["drug", "ensembl_gene_id", "direction"]]
                            .to_csv(index=False).encode()).hexdigest()
    (tmp_path / "signature_lock.json").write_text(json.dumps(
        {"sha256_drug_gene_direction": digest}))
    assert len(verify_lock(tmp_path)) == 1
    df.assign(direction="sensitivity").to_csv(tmp_path / "locked_signatures.csv", index=False)
    with pytest.raises(SignatureLockError):
        verify_lock(tmp_path)


def test_series_expression_and_probe_collapse(tmp_path):
    text = ('!Series_title\t"SYN"\n!series_matrix_table_begin\n"ID_REF"\t"GSM1"\t"GSM2"\n'
            '"p1"\t500\t800\n"p2"\t50\t60\n"p3"\t300\t200\n!series_matrix_table_end\n')
    path = tmp_path / "s.txt.gz"
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    e = read_series_expression(path)
    pm = pd.DataFrame({"probe_id": ["p1", "p2", "p3"], "gene_symbol": ["A", "A", "B"],
                       "usable": [True, True, True]})
    g, info = probes_to_genes(e, pm)
    assert info["log2_applied"] and list(g.columns) == ["A", "B"]
    assert g.loc["GSM1", "A"] == pytest.approx(np.log2(500))     # highest-mean probe kept


def test_evaluate_orientation():
    rng = np.random.default_rng(0)
    y = pd.Series([1] * 20 + [0] * 60, dtype=float)
    score = pd.Series(np.r_[rng.normal(-1, 1, 20), rng.normal(1, 1, 60)])  # low = pCR
    out = evaluate(score, y, None, rng)
    assert out["auroc"] > 0.8 and out["unadj_or_per_sd"] < 1
