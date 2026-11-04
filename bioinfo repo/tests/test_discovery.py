"""Discovery logic on SYNTHETIC data with a planted signal."""

import numpy as np
import pandas as pd
import pytest

from drugresponse_omics.biomarker_discovery import (
    associate,
    filter_genes_discovery,
    select_signature,
)
from drugresponse_omics.differential_expression import define_groups


def _synthetic(n=45, g=300, seed=3):
    rng = np.random.default_rng(seed)
    idx = [f"SIDM{i:05d}" for i in range(n)]
    X = pd.DataFrame(rng.normal(5, 1, size=(n, g)), index=idx,
                     columns=[f"ENSGSYN{j}" for j in range(g)])
    ln = pd.Series(1.5 * X["ENSGSYN0"] - 1.5 * X["ENSGSYN1"] + rng.normal(0, 1, n), index=idx)
    resp = pd.DataFrame({"ln_ic50": ln, "auc": ln / 10 + rng.normal(0, 0.05, n)})
    tn = pd.Series((np.arange(n) % 2).astype(float), index=idx)
    return X, resp, tn


def test_filter_genes_discovery():
    X = pd.DataFrame({"low": [0.0] * 10, "var": np.arange(10.0), "flat": [5.0] * 10})
    genes, st = filter_genes_discovery(X, top_variable=1)
    assert genes == ["var"] and st["genes_expressed"] == 2


def test_planted_signal_recovered_and_signature_rule():
    X, resp, tn = _synthetic()
    tab = associate(X, resp, tn)
    assert bool(tab.loc["ENSGSYN0", "discovery_hit"]) and tab.loc["ENSGSYN0", "score"] > 0
    assert bool(tab.loc["ENSGSYN1", "discovery_hit"]) and tab.loc["ENSGSYN1", "score"] < 0
    assert tab["discovery_hit"].sum() < 10          # noise genes mostly not hits
    sig, basis = select_signature(tab, size=50)
    assert len(sig) == 50 and basis.startswith("all same-sign")
    assert {"ENSGSYN0", "ENSGSYN1"} <= set(sig.index)
    assert sig["same_sign"].all()
    sig2, basis2 = select_signature(tab, size=2)
    assert basis2 == "discovery hits" and set(sig2.index) == {"ENSGSYN0", "ENSGSYN1"}


def test_define_groups_tertiles():
    r = pd.Series(np.arange(30.0), index=[f"M{i}" for i in range(30)])
    sens, res = define_groups(r, 1 / 3)
    assert list(sens) == [f"M{i}" for i in range(10)]
    assert list(res) == [f"M{i}" for i in range(20, 30)]


def test_signature_lock_is_immutable(tmp_path):
    from drugresponse_omics.biomarker_discovery import _lock_signatures

    X, resp, tn = _synthetic()
    tab = associate(X, resp, tn)
    sig, basis = select_signature(tab, size=5)
    sym = pd.Series({g: g for g in X.columns})
    first = _lock_signatures({"syn": (sig, basis)}, sym, tmp_path)
    again = _lock_signatures({"syn": (sig, basis)}, sym, tmp_path)
    assert again["locked_utc"] == first["locked_utc"]           # timestamp preserved
    before = (tmp_path / "locked_signatures.csv").read_text()
    other, _ = select_signature(tab, size=6)
    with pytest.raises(RuntimeError, match="differ from the existing lock"):
        _lock_signatures({"syn": (other, basis)}, sym, tmp_path)
    assert (tmp_path / "locked_signatures.csv").read_text() == before  # not overwritten
