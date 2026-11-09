import pandas as pd
import pytest
from pydantic import ValidationError

from drug_memory_atlas.config import datasets_config
from drug_memory_atlas.data.geo import parse_soft, sample_table
from drug_memory_atlas.data.metadata import MappingError, SampleMetadata, map_conditions

CFG = {
    "cancer_type": "colorectal",
    "conditions": {
        "CTRL": {"match_title": "^CTRL", "condition_class": "vehicle", "batch": "A"},
        "DTP": {"match_title": "^CPT_", "condition_class": "on_treatment", "treatment_duration_days": 28},
        "REGROW": {"match_title": "^RG", "condition_class": "post_withdrawal", "withdrawal_duration_days": None},
    },
}

SOFT = """^SERIES = GSE1
!Series_title = Test
^SAMPLE = GSM1
!Sample_title = CTRL1
!Sample_characteristics_ch1 = treatment: DMSO
!Sample_supplementary_file_1 = ftp://ftp.ncbi.nlm.nih.gov/geo/x.txt.gz
^SAMPLE = GSM2
!Sample_title = CPT_1
!Sample_characteristics_ch1 = treatment duration: 8 weeks
!Sample_supplementary_file_1 = NONE
"""


def test_parse_soft_and_sample_table():
    series, samples = parse_soft(SOFT)
    assert series["title"] == ["Test"]
    rows = sample_table(samples)
    assert [r["accession"] for r in rows] == ["GSM1", "GSM2"]
    assert rows[0]["char_treatment"] == "DMSO"
    assert rows[1]["char_treatment_duration"] == "8 weeks"
    assert rows[1]["supplementary_files"] == ""  # NONE dropped


def test_mapping_assigns_and_preserves_original():
    df = pd.DataFrame({"accession": ["GSM1", "GSM2", "GSM3"], "title": ["CTRL1", "CPT_1", "RG_2"]})
    out = map_conditions(df, "GSE1", CFG)
    assert list(out.condition) == ["CTRL", "DTP", "REGROW"]
    assert "orig_title" in out.columns
    assert out.loc[2, "withdrawal_duration_days"] is None or pd.isna(out.loc[2, "withdrawal_duration_days"])


def test_unmatched_sample_is_an_error():
    df = pd.DataFrame({"accession": ["GSM9"], "title": ["mystery"]})
    with pytest.raises(MappingError, match="nothing"):
        map_conditions(df, "GSE1", CFG)


def test_ambiguous_sample_is_an_error():
    cfg = {
        "conditions": {
            "a": {"match_title": "x", "condition_class": "vehicle"},
            "b": {"match_title": "x", "condition_class": "vehicle"},
        }
    }
    with pytest.raises(MappingError):
        map_conditions(pd.DataFrame({"accession": ["G1"], "title": ["x"]}), "S", cfg)


def test_duplicate_sample_ids_rejected():
    df = pd.DataFrame({"accession": ["GSM1", "GSM1"], "title": ["CTRL1", "CTRL2"]})
    with pytest.raises(MappingError, match="duplicate"):
        map_conditions(df, "GSE1", CFG)


def test_withdrawal_duration_only_for_post_withdrawal():
    with pytest.raises(ValidationError):
        SampleMetadata(
            study_id="s", sample_id="x", condition="c", condition_class="vehicle", withdrawal_duration_days=14
        )


def test_negative_durations_rejected():
    with pytest.raises(ValidationError):
        SampleMetadata(
            study_id="s", sample_id="x", condition="c", condition_class="on_treatment", treatment_duration_days=-1
        )


@pytest.mark.parametrize("acc", ["GSE145356", "GSE279162"])
def test_project_config_maps_real_sample_tables(acc):
    """Every real GEO sample must map to exactly one configured condition."""
    from drug_memory_atlas.config import REPORTS_DIR

    table = pd.read_csv(REPORTS_DIR / "data_audit/geo_sample_tables" / f"{acc}_samples.csv", dtype=str)
    out = map_conditions(table[["accession", "title"]], acc, datasets_config()[acc])
    assert len(out) == len(table)
