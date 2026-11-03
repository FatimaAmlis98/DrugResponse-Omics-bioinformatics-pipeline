"""Shared fixtures.

ALL DATA CREATED HERE IS SYNTHETIC. It exists only to exercise the software and has no
biological meaning. Cell-line names are prefixed 'SYN' so they can never be mistaken
for real models.
"""

from __future__ import annotations

import gzip
import shutil
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from drugresponse_omics.config import load_config
from drugresponse_omics.data_manifest import ManifestEntry, sha256sum, upsert_entry

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _register(cfg, dataset: str, key: str, path: Path) -> None:
    upsert_entry(cfg.path("manifest"), ManifestEntry(
        dataset=dataset, file_key=key, source_url="SYNTHETIC://test", release="SYNTHETIC",
        local_path=str(path.relative_to(cfg.root)), download_utc="2026-01-01T00:00:00Z",
        size_bytes=path.stat().st_size, sha256=sha256sum(path), license="SYNTHETIC test data",
    ))


@pytest.fixture()
def synthetic_project(tmp_path: Path):
    """A temporary project with SYNTHETIC raw files registered in its manifest.

    Design (known ground truth for assertions):
    * 30 SYNTHETIC breast lines (SYN01..SYN30) + 10 SYNTHETIC lung lines (SYN31..SYN40).
    * DepMap expression exists for SYN01..SYN28 and all lung lines.
    * GDSC2 drug 1001 'Paclitaxel' screened on all 40; drug 1002 'Doxorubicin' on SYN01..SYN12
      (+ lung); one paclitaxel LN_IC50 is missing (SYN05).
    * CTRP: paclitaxel on SYN01..SYN20 (+ SYN99 breast, not in DepMap); doxorubicin absent.
    """
    root = tmp_path / "proj"
    shutil.copytree(PROJECT_ROOT / "config", root / "config")
    cfg = load_config(root / "config" / "project.yaml")
    raw = cfg.path("raw")
    rng = np.random.default_rng(0)

    lines = [f"SYN{i:02d}" for i in range(1, 41)]
    lineage = ["Breast"] * 30 + ["Lung"] * 10
    model = pd.DataFrame({
        "ModelID": [f"ACH-{i:06d}" for i in range(1, 41)],
        "CellLineName": [f"SYN-{i:02d}" for i in range(1, 41)],
        "StrippedCellLineName": lines,
        "OncotreeLineage": lineage,
        "SangerModelID": [f"SIDM{i:05d}" for i in range(1, 41)],
        "COSMICID": [900000 + i for i in range(1, 41)],
        "RRID": [f"CVCL_S{i:03d}" for i in range(1, 41)],
    })
    (raw / "depmap").mkdir(parents=True)
    model.to_csv(raw / "depmap" / "Model.csv", index=False)
    with_expr = model[(model.index < 28) | (model.index >= 30)]
    expr = pd.DataFrame(rng.normal(size=(len(with_expr), 5)),
                        columns=[f"SYNGENE{j} ({j})" for j in range(5)])
    expr.insert(0, "ModelID", with_expr["ModelID"].to_numpy())
    expr.to_csv(raw / "depmap" / "expr.csv", index=False)

    rows = []
    for i, _name in enumerate(lines, start=1):
        tcga = "BRCA" if i <= 30 else "LUAD"
        for did, dname in ((1001, "Paclitaxel"), (1002, "Doxorubicin")):
            if did == 1002 and 12 < i <= 30:
                continue
            val = np.nan if (did == 1001 and i == 5) else rng.normal()
            rows.append({"COSMIC_ID": 900000 + i, "CELL_LINE_NAME": f"SYN-{i:02d}",
                         "SANGER_MODEL_ID": f"SIDM{i:05d}", "TCGA_DESC": tcga,
                         "DRUG_ID": did, "DRUG_NAME": dname, "LN_IC50": val,
                         "AUC": rng.uniform()})
    (raw / "gdsc2").mkdir(parents=True)
    pd.DataFrame(rows).to_csv(raw / "gdsc2" / "fitted.csv", index=False)
    pd.DataFrame({"DRUG_ID": [1001, 1002, 1003], "DRUG_NAME": ["Paclitaxel", "Doxorubicin",
                                                               "Docetaxel"],
                  "SYNONYMS": ["Taxol", "Adriamycin", ""]}).to_csv(
        raw / "gdsc2" / "compounds.csv", index=False)

    ccl = pd.DataFrame({"master_ccl_id": list(range(1, 21)) + [99],
                        "ccl_name": [f"SYN{i:02d}" for i in range(1, 21)] + ["SYN99"],
                        "ccle_primary_site": ["breast"] * 21})
    exp = pd.DataFrame({"experiment_id": range(1, 22), "master_ccl_id": ccl["master_ccl_id"]})
    cpd = pd.DataFrame({"master_cpd_id": [501, 502], "cpd_name": ["paclitaxel", "vorinostat"]})
    curves = pd.DataFrame({"experiment_id": range(1, 22), "master_cpd_id": 501,
                           "area_under_curve": rng.uniform(5, 15, 21)})
    (raw / "ctrp").mkdir(parents=True)
    zpath = raw / "ctrp" / "ctrp.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        for name, df in (("v20.data.curves_post_qc.txt", curves),
                         ("v20.meta.per_experiment.txt", exp),
                         ("v20.meta.per_cell_line.txt", ccl),
                         ("v20.meta.per_compound.txt", cpd)):
            zf.writestr(f"CTRPv2/{name}", df.to_csv(sep="\t", index=False))

    (raw / "geo").mkdir(parents=True)
    geo = raw / "geo" / "GSE_SYNTH_series_matrix.txt.gz"
    header = "\n".join([
        '!Series_title\t"SYNTHETIC cohort"',
        '!Sample_title\t"s1"\t"s2"\t"s3"',
        '!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"',
        '!Sample_platform_id\t"GPL96"\t"GPL96"\t"GPL96"',
        '!Sample_characteristics_ch1\t"pathologic_response_pcr_rd: pCR"\t'
        '"pathologic_response_pcr_rd: RD"\t"pathologic_response_pcr_rd: RD"',
        '!Sample_characteristics_ch1\t"er_status_ihc: P"\t"er_status_ihc: N"\t"er_status_ihc: P"',
        "!series_matrix_table_begin",
        '"ID_REF"\t"GSM1"\t"GSM2"\t"GSM3"',
        "!series_matrix_table_end",
    ])
    with gzip.open(geo, "wt") as fh:
        fh.write(header + "\n")

    _register(cfg, "depmap", "model_metadata", raw / "depmap" / "Model.csv")
    _register(cfg, "depmap", "expression_tpm_log1p", raw / "depmap" / "expr.csv")
    _register(cfg, "gdsc2", "fitted_dose_response", raw / "gdsc2" / "fitted.csv")
    _register(cfg, "gdsc2", "screened_compounds", raw / "gdsc2" / "compounds.csv")
    _register(cfg, "ctrp_v2", "expanded_dataset", zpath)
    _register(cfg, "gse25065", "series_matrix", geo)
    return cfg
