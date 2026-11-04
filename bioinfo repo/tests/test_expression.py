"""Tests for expression scale handling (SYNTHETIC data only)."""

import numpy as np
import pandas as pd
import pytest

from drugresponse_omics.expression import detect_tpm_scale, to_matrix


def _tpm(n_models=3, n_genes=200, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.gamma(0.5, 1.0, size=(n_models, n_genes))
    return pd.DataFrame(x / x.sum(axis=1, keepdims=True) * 1e6,
                        index=[f"SIDM{i}" for i in range(n_models)],
                        columns=[f"ENSGSYN{j}" for j in range(n_genes)])


def test_detect_scale_linear_and_log():
    tpm = _tpm()
    assert detect_tpm_scale(tpm) == "linear"
    assert detect_tpm_scale(np.log2(tpm + 1)) == "log2p1"
    with pytest.raises(ValueError, match="Cannot determine"):
        detect_tpm_scale(tpm / 7)


def test_to_matrix_never_double_logs():
    tpm = _tpm()
    for values, label in ((tpm, "linear"), (np.log2(tpm + 1), "log")):
        long = values.stack().rename("rsem_tpm").reset_index()
        long.columns = ["model_id", "ensembl_gene_id", "rsem_tpm"]
        long["gene_symbol"] = long["ensembl_gene_id"]
        long["data_source"] = "Broad"
        mat, _ = to_matrix(long, ["Broad"])
        np.testing.assert_allclose(mat.loc[tpm.index, tpm.columns].to_numpy(),
                                   np.log2(tpm + 1).to_numpy(), err_msg=label)
