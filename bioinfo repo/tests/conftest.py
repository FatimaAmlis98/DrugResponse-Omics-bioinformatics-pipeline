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

    Ground truth used by the assertions in test_audit.py:
    * CMP models SIDM00001..40: 1-30 tissue Breast, 31-40 Lung. Model 41 'SYN01-BL' is a
      matched normal whose CCLE_ID prefix collides with SYN01 (must not steal the match).
    * RNA-seq: models 1-28 from Broad; model 3 also Sanger; models 29-30 have none; lung all.
    * GDSC2 drug 1080 on all 40 lines (SYN05 LN_IC50 missing); drug 1511 on 1-12 + lung.
    * CTRP: paclitaxel on SYN01..SYN20 with 10 doses, SYN21 with only 4 doses (unusable),
      SYN99 unknown; doxorubicin on SYN01..SYN10.
    """
    root = tmp_path / "proj"
    shutil.copytree(PROJECT_ROOT / "config", root / "config")
    cfg = load_config(root / "config" / "project.yaml")
    raw = cfg.path("raw")
    rng = np.random.default_rng(0)

    ids = [f"SIDM{i:05d}" for i in range(1, 42)]
    names = [f"SYN{i:02d}" for i in range(1, 41)] + ["SYN01-BL"]
    models = pd.DataFrame({
        "model_id": ids, "model_name": names,
        "tissue": ["Breast"] * 30 + ["Lung"] * 10 + ["Haematopoietic and Lymphoid"],
        "CCLE_ID": [f"SYN{i:02d}_BREAST" for i in range(1, 31)]
        + [f"SYN{i:02d}_LUNG" for i in range(31, 41)] + ["SYN01_MATCHED_NORMAL_TISSUE"],
        "synonyms": [None] * 41,
    })
    (raw / "cmp").mkdir(parents=True)
    models.to_csv(raw / "cmp" / "model_list.csv", index=False)

    # Stored as log2(TPM+1), like the real CMP release (TPMs sum to 1e6 per model).
    rows = []
    for i in list(range(1, 29)) + list(range(31, 41)):
        for src in ("Broad", "Sanger") if i == 3 else ("Broad",):
            tpm = rng.gamma(2, 5, size=5)
            tpm = tpm / tpm.sum() * 1e6
            for j in range(5):
                rows.append({"model_id": ids[i - 1], "gene_symbol": f"SYNGENE{j}",
                             "ensembl_gene_id": f"ENSGSYN{j}",
                             "rsem_tpm": float(np.log2(tpm[j] + 1)), "data_source": src})
    rz = raw / "cmp" / "rnaseq.zip"
    with zipfile.ZipFile(rz, "w") as zf:
        zf.writestr("rnaseq_SYN.csv", pd.DataFrame(rows).to_csv(index=False))

    g = []
    for i in range(1, 41):
        for did, dname in ((1080, "Paclitaxel"), (1511, "Epirubicin")):
            if did == 1511 and 12 < i <= 30:
                continue
            g.append({"COSMIC_ID": 900000 + i, "CELL_LINE_NAME": names[i - 1],
                      "SANGER_MODEL_ID": ids[i - 1], "TCGA_DESC": "BRCA" if i <= 30 else "LUAD",
                      "DRUG_ID": did, "DRUG_NAME": dname,
                      "LN_IC50": np.nan if (did == 1080 and i == 5) else rng.normal(),
                      "AUC": rng.uniform(), "MIN_CONC": 0.001, "MAX_CONC": 1.0})
    (raw / "gdsc2").mkdir(parents=True)
    pd.DataFrame(g).to_csv(raw / "gdsc2" / "fitted.csv", index=False)
    pd.DataFrame({"DRUG_ID": [1080, 1511, 133], "DRUG_NAME": ["Paclitaxel", "Epirubicin",
                                                              "Doxorubicin"],
                  "SYNONYMS": ["Taxol", "Ellence", "Adriamycin"]}).to_csv(
        raw / "gdsc2" / "compounds.csv", index=False)

    c = []
    doses = np.linspace(-2, 1, 10)
    for drug, lines in (("paclitaxel", [f"SYN{i:02d}" for i in range(1, 21)] + ["SYN99"]),
                        ("doxorubicin", [f"SYN{i:02d}" for i in range(1, 11)])):
        for line in lines:
            for d in doses:
                c.append({"cell_line": line, "drug": drug, "replicate": 1, "dose": d,
                          "response": float(rng.uniform())})
    for d in doses[:4]:
        c.append({"cell_line": "SYN21", "drug": "paclitaxel", "replicate": 1, "dose": d,
                  "response": 0.5})
    (raw / "ctrp").mkdir(parents=True)
    pd.DataFrame(c).to_csv(raw / "ctrp" / "replicates.csv", index=False)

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

    _register(cfg, "cell_model_passports", "model_list", raw / "cmp" / "model_list.csv")
    _register(cfg, "cell_model_passports", "rnaseq_all", rz)
    _register(cfg, "gdsc2", "fitted_dose_response", raw / "gdsc2" / "fitted.csv")
    _register(cfg, "gdsc2", "screened_compounds", raw / "gdsc2" / "compounds.csv")
    _register(cfg, "ctrp_v2", "raw_replicates", raw / "ctrp" / "replicates.csv")
    _register(cfg, "gse25065", "series_matrix", geo)
    return cfg
