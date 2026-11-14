import pandas as pd

from stressnet.ids import IdMapper, orf_from_costanzo_strain


def _features():
    cols = ["sgdid", "feature_type", "feature_qualifier", "feature_name", "standard_name", "alias"]
    rows = [("S1", "ORF", "Verified", "YAL056C-A", None, "YAL058C-A"),
            ("S2", "ORF", "Verified", "YCR061W", "TVS1", "YCR062W"),
            ("S3", "ORF", "Verified", "YLR113W", "HOG1", "SSK3|X1"),
            ("S4", "ORF", "Verified", "YBR001C", "AAA1", "X1"),
            ("S5", "chromosome", None, "chrI", None, None)]
    return pd.DataFrame(rows, columns=cols)


def test_mapping_statuses():
    m = IdMapper(_features())
    out = m.map_many(["YCR061W", "ycr061w", "YCR062W", "hog1", "X1", "YZZ999W", None]).set_index("source_id")
    assert out.loc["YCR061W", "mapping_status"] == "exact"
    assert out.loc["ycr061w", "orf"] == "YCR061W"
    assert out.loc["YCR062W", ["orf", "mapping_status"]].tolist() == ["YCR061W", "alias"]
    assert out.loc["hog1", ["orf", "mapping_status"]].tolist() == ["YLR113W", "standard_name"]
    assert out.loc["X1", "mapping_status"] == "ambiguous"
    assert out.loc["YZZ999W", "mapping_status"] == "unmapped"
    assert len(out) == 7  # nothing silently dropped


def test_costanzo_strain_ids():
    assert orf_from_costanzo_strain("YAL002W_sn273") == "YAL002W"
    assert orf_from_costanzo_strain("YMR186W_sn2174_T30") == "YMR186W"
    assert orf_from_costanzo_strain("YPL060C-A_sn3884") == "YPL060C-A"
