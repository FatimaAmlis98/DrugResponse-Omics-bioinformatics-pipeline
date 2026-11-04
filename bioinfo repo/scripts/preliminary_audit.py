"""Preliminary Phase 2 audit on the files acquired so far (GDSC2, Cell Model Passports, GEO).

Writes:
  results/tables/gdsc2_drug_coverage_preliminary.csv
  results/tables/clinical_cohort_summary.csv
  results/tables/clinical_crosstabs.csv

Expression matching and CTRP are NOT included (files not yet acquired); the full
`drugresponse-omics audit` supersedes this script once they are.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from drugresponse_omics.audit import (
    min_detectable_correlation,
    parse_geo_series_matrix,
    summarise_clinical_cohort,
)
from drugresponse_omics.config import load_config
from drugresponse_omics.data_manifest import require_in_manifest
from drugresponse_omics.harmonization import find_compound_records

ROOT = Path(__file__).resolve().parents[1]
cfg = load_config(ROOT / "config" / "project.yaml")
man, tables = cfg.path("manifest"), cfg.path("tables")

gdsc = pd.read_excel(require_in_manifest(man, "gdsc2", "fitted_dose_response", ROOT))
cpds = pd.read_csv(require_in_manifest(man, "gdsc2", "screened_compounds", ROOT))
cmp_models = pd.read_csv(require_in_manifest(man, "cell_model_passports", "model_list", ROOT),
                         low_memory=False)
breast = set(gdsc.loc[gdsc.TCGA_DESC == "BRCA", "SANGER_MODEL_ID"])
cmp_breast = cmp_models[cmp_models.model_id.isin(breast)]
with_rnaseq_flag = set(cmp_breast.loc[cmp_breast.rnaseq_data.astype(str) == "True", "model_id"])

rows = []
drugs = {**cfg.drugs["drugs"], **cfg.drugs["alternatives"]}
for label, spec in drugs.items():
    hits = find_compound_records(cpds, spec["synonyms"], id_col="DRUG_ID", name_col="DRUG_NAME",
                                 synonym_col="SYNONYMS")
    ids = list(hits.compound_id) if len(hits) else []
    in_gdsc2 = [i for i in ids if (gdsc.DRUG_ID.astype(str) == i).any()]
    if not in_gdsc2:
        rows.append({"drug": label, "role": "primary" if label in cfg.drugs["drugs"] else
                     "alternative", "compound_ids_in_annotation": ";".join(ids),
                     "drug_id": "", "n_breast_lines": 0,
                     "note": "no GDSC2 response records (annotation IDs are GDSC1-only)"
                     if ids else "not in GDSC compound annotation"})
        continue
    for did in in_gdsc2:
        s = gdsc[gdsc.DRUG_ID.astype(str) == did]
        b = s[s.TCGA_DESC == "BRCA"]
        n = b.SANGER_MODEL_ID.nunique()
        rows.append({
            "drug": label, "role": "primary" if label in cfg.drugs["drugs"] else "alternative",
            "compound_ids_in_annotation": ";".join(ids), "drug_id": did,
            "drug_name": s.DRUG_NAME.iloc[0], "n_lines_all_tissues": s.SANGER_MODEL_ID.nunique(),
            "n_breast_lines": n,
            "n_breast_with_cmp_rnaseq_flag": len(set(b.SANGER_MODEL_ID) & with_rnaseq_flag),
            "n_breast_duplicates": int(b.duplicated("SANGER_MODEL_ID").sum()),
            "missing_ln_ic50": int(b.LN_IC50.isna().sum()),
            "min_conc_uM": float(s.MIN_CONC.min()), "max_conc_uM": float(s.MAX_CONC.max()),
            "pct_breast_ic50_above_max_conc": round(
                100 * float((b.LN_IC50 > np.log(b.MAX_CONC)).mean()), 1),
            "min_detectable_rho_alpha05": round(min_detectable_correlation(n), 3),
            "meets_discovery_target": n >= cfg.project["feasibility"][
                "min_discovery_cell_lines_per_drug"],
            "note": "",
        })
cov = pd.DataFrame(rows)
cov.to_csv(tables / "gdsc2_drug_coverage_preliminary.csv", index=False)
print(cov.to_string(index=False))

clin, xtabs = [], []
specs = {"GSE25065": ("pathologic_response_pcr_rd", ["type_taxane", "er_status_ihc",
                                                     "pam50_class"]),
         "GSE20271": ("pcr or rd", ["treatment received (1=fac, 2=t/fac)", "er status",
                                    "her 2 status"])}
for acc, (resp, by) in specs.items():
    series, s = parse_geo_series_matrix(require_in_manifest(man, acc.lower(), "series_matrix",
                                                            ROOT))
    clin.append(summarise_clinical_cohort(acc, series, s))
    for col in by:
        ct = pd.crosstab(s[col], s[resp])
        for level, r in ct.iterrows():
            xtabs.append({"accession": acc, "variable": col, "level": level,
                          **{f"n_{k}": int(v) for k, v in r.items()}})
pd.DataFrame(clin).to_csv(tables / "clinical_cohort_summary.csv", index=False)
pd.DataFrame(xtabs).to_csv(tables / "clinical_crosstabs.csv", index=False)
print(pd.DataFrame(xtabs).to_string(index=False))
