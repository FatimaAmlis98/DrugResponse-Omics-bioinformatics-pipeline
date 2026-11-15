"""Tests for identifier harmonisation (SYNTHETIC data only)."""

import pandas as pd

from drugresponse_omics.harmonization import (
    find_compound_records,
    map_cell_lines,
    normalize_cell_line_name,
    normalize_drug_name,
)


def test_normalize_cell_line_name():
    assert normalize_cell_line_name("MDA-MB-231") == "MDAMB231"
    assert normalize_cell_line_name("t47d ") == "T47D"
    assert normalize_cell_line_name(None) == ""
    assert normalize_cell_line_name(float("nan")) == ""


def test_normalize_drug_name():
    assert normalize_drug_name("5-Fluorouracil") == "5fluorouracil"
    assert normalize_drug_name(None) == ""


def _ref():
    return pd.DataFrame({
        "ModelID": ["ACH-1", "ACH-2", "ACH-3", "ACH-4", "ACH-5"],
        "Stripped": ["SYNA", "SYNB", "SYNC", "SYND", "SYND"],
        "Sanger": ["SIDM1", "SIDM2", None, None, None],
        "COSMIC": [11.0, None, 33.0, None, None],
    })


def test_map_cell_lines_priority_and_unmatched_kept():
    src = pd.DataFrame({
        "id": ["s1", "s2", "s3", "s4", "s5"],
        "name": ["SYN-A", "wrong-name", "SYN-C", "SYN-D", "SYN-Z"],
        "sanger": ["SIDM1", "SIDM2", None, None, None],
        "cosmic": [None, None, 33, None, None],
    })
    out = map_cell_lines(src, _ref(), source_label="SYN",
                         source_cols={"id": "id", "name": "name", "sanger": "sanger",
                                      "cosmic": "cosmic"},
                         reference_cols={"id": "ModelID", "name": "Stripped",
                                         "sanger": "Sanger", "cosmic": "COSMIC"})
    by_id = out.set_index("source_id")
    assert len(out) == 5  # nothing dropped
    assert by_id.loc["s1", "match_method"] == "sanger"
    assert by_id.loc["s2", "reference_id"] == "ACH-2"  # ID beats a wrong name
    assert by_id.loc["s3", "match_method"] == "cosmic"
    assert by_id.loc["s4", "match_method"] == "ambiguous"
    assert by_id.loc["s4", "reference_id"] == ""
    assert by_id.loc["s5", "match_method"] == "unmatched"


def test_find_compound_records_exact_only():
    compounds = pd.DataFrame({
        "id": [1, 2, 3],
        "name": ["Paclitaxel", "nab-paclitaxel", "Doxorubicin"],
        "syn": ["Taxol", "", "Adriamycin, DOX"],
    })
    hits = find_compound_records(compounds, ["paclitaxel"], id_col="id", name_col="name",
                                 synonym_col="syn")
    assert list(hits["compound_id"]) == ["1"]
    hits = find_compound_records(compounds, ["Adriamycin"], id_col="id", name_col="name",
                                 synonym_col="syn")
    assert list(hits["compound_id"]) == ["3"]


def test_map_names_tiered_prefers_exact_over_prefix():
    from drugresponse_omics.harmonization import map_names_tiered

    ref = pd.DataFrame({
        "model_id": ["SIDM1", "SIDM2", "SIDM3"],
        "model_name": ["SYN1143", "SYN1143-BL", "SYNX"],
        "CCLE_ID": ["SYN1143_BREAST", "SYN1143_MATCHED_NORMAL_TISSUE", None],
        "synonyms": [None, None, "SYN-OLD;SYN-OTHER"],
    })
    out = map_names_tiered(["SYN1143", "SYN-OLD", "NOPE", "SYN1143"], ref, id_col="model_id",
                           tiers=[("model_name", "exact"), ("CCLE_ID", "prefix"),
                                  ("synonyms", "list")], source_label="SYN").set_index("source_id")
    assert len(out) == 3  # duplicates collapsed
    assert out.loc["SYN1143", "reference_id"] == "SIDM1"
    assert out.loc["SYN-OLD", "reference_id"] == "SIDM3"
    assert out.loc["NOPE", "match_method"] == "unmatched"
