"""Parsers for the raw downloaded files (data/raw). No values are ever typed in by hand:
every gene identifier returned here is read from a file on disk, and each record keeps
the source file, sheet, row and column it came from."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

# Systematic nuclear ORF names (e.g. YAL012W, YAL058C-A) plus mitochondrial Q0xxxx.
ORF_RE = re.compile(r"^(Y[A-P][LR]\d{3}[WC](?:-[A-Z])?|Q\d{4})$")

BASAL_FILE = "pgen.1002353.s005_TableS1.xls"
ACQUIRED_FILE = "pgen.1002353.s006_TableS2.xls"


def _first_token(cell) -> str | None:
    if not isinstance(cell, str):
        return None
    tok = cell.strip().split()
    return tok[0] if tok else None


def parse_basal(raw_dir: Path) -> pd.DataFrame:
    """Berry & Gasch 2011 Table S1: strains with a fitness defect after 2 h 0.4 mM H2O2
    (no pretreatment; q < 0.05). One identifier per row in column A below a text header."""
    path = Path(raw_dir) / BASAL_FILE
    df = pd.read_excel(path, sheet_name="Sheet1", header=None, dtype=str)
    recs = []
    for i, cell in df[0].items():
        tok = _first_token(cell)
        if tok is None or i < 4:  # rows 0-3 are title/legend text
            continue
        recs.append({"source_id": tok, "set": "basal", "condition": "H2O2_0.4mM_no_pretreatment",
                     "source_file": BASAL_FILE, "source_row": int(i) + 1, "source_col": "A"})
    return pd.DataFrame(recs)


def parse_acquired(raw_dir: Path) -> pd.DataFrame:
    """Berry & Gasch 2011 Table S2: mutants defective in acquiring H2O2 tolerance after each
    pretreatment. Condition names are read from the header row (row 6 in Excel); the
    identifier is the first whitespace token of each cell (the rest of the cell is an
    annotation string ending in '| <neighbouring ORF>', which is NOT the hit)."""
    path = Path(raw_dir) / ACQUIRED_FILE
    df = pd.read_excel(path, sheet_name="Sheet1", header=None, dtype=str)
    hdr_idx = next(i for i, row in df.iterrows()
                   if any(isinstance(v, str) and v.strip() == "NaCl" for v in row.values))
    header = df.iloc[hdr_idx]
    cond_cols = {int(c): str(v).strip() for c, v in header.items() if isinstance(v, str) and v.strip()}
    recs = []
    for c, cond in cond_cols.items():
        for i in range(hdr_idx + 1, len(df)):
            tok = _first_token(df.iat[i, c])
            if tok is None:
                continue
            recs.append({"source_id": tok, "set": "acquired", "condition": cond,
                         "source_file": ACQUIRED_FILE, "source_row": i + 1,
                         "source_col": chr(ord("A") + c)})
    return pd.DataFrame(recs)


def parse_sgd_features(path: Path) -> pd.DataFrame:
    """SGD_features.tab (no header; column layout documented in SGD_features.README)."""
    cols = ["sgdid", "feature_type", "feature_qualifier", "feature_name", "standard_name",
            "alias", "parent", "secondary_sgdid", "chromosome", "start", "stop", "strand",
            "genetic_position", "coord_version", "seq_version", "description"]
    return pd.read_csv(path, sep="\t", header=None, names=cols, dtype=str, quoting=3)
