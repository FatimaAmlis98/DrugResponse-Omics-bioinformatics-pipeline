"""Integration checks against the downloaded raw data and the built processed files.
Skipped automatically when the data are not present (e.g. fresh clone before download)."""

from pathlib import Path

import pandas as pd
import pytest

from stressnet.ingest import parse_acquired, parse_basal

ROOT = Path(__file__).resolve().parents[1]
BG = ROOT / "data" / "raw" / "berry_gasch_2011"
PROC = ROOT / "data" / "processed"

needs_raw = pytest.mark.skipif(not (BG / "pgen.1002353.s006_TableS2.xls").exists(), reason="raw data not downloaded")
needs_proc = pytest.mark.skipif(not (PROC / "gene_sets.csv").exists(), reason="processed data not built")


@needs_raw
def test_published_counts_reproduced():
    b = set(parse_basal(BG).source_id)
    a = parse_acquired(BG)
    s = {c: set(g.source_id) for c, g in a.groupby("condition")}
    n, h, d = s["NaCl"], s["HS"], s["DTT"]
    assert len(b) == 202
    # Table S2 has 1 / 3 / 2 '#N/A' gene cells in the NaCl / HS / DTT columns
    assert (len(n) + 1, len(h) + 3, len(d) + 2) == (225, 308, 497)
    assert len(n | h | d) + 6 == 841
    assert len(n & h & d) == 28
    assert (len((n & h) - d), len((n & d) - h), len((h & d) - n)) == (42, 25, 66)


@needs_proc
def test_processed_files_consistent():
    gs = pd.read_csv(PROC / "gene_sets.csv", index_col=0)
    gim = pd.read_csv(PROC / "gi_metrics.csv", index_col=0)
    cov = pd.read_csv(PROC / "covariates.csv", index_col=0)
    assert gs.index.is_unique and gs.index.equals(gim.index) and gs.index.equals(cov.index)
    assert set(gs["category"]) == {"basal_only", "acquired_only", "both", "none"}
    assert (gs["basal"] == gs["category"].isin(["basal_only", "both"])).all()
    assert (gs["acquired"] == (gs["acq_NaCl"] | gs["acq_HS"] | gs["acq_DTT"])).all()
    assert gs.loc[gs["category"] != "none", "source_cells"].notna().all()
    assert gs["basal"].sum() == 202 and gs["acquired"].sum() == 835
