# Phase 2: dataset acquisition and feasibility audit

**Date:** 2026-11-03. **Status: PASSED.** All feasibility targets are met for both approved drugs. One open decision remains on anthracycline replication (§5).

Every number below comes from `drugresponse-omics audit` (`src/drugresponse_omics/audit.py`), which reads only files registered with SHA256 in `data/manifest.csv`. Output tables are in `results/tables/`:
- `dataset_summary.csv`
- `drug_coverage.csv`
- `cell_line_overlap.csv`
- `cell_line_mapping.csv`
- `drug_mapping.csv`
- `clinical_cohort_summary.csv`
- `expression_sources.csv`

`clinical_crosstabs.csv` and `gdsc2_drug_coverage_preliminary.csv`, which also covers the alternative drugs, come from `scripts/preliminary_audit.py`.

## 1. Data acquired

| Dataset | File | Size | Integrity |
|---|---|---|---|
| GDSC2 r8.5 | `GDSC2_fitted_dose_response_27Oct23.xlsx`, compounds, cell-line details | 21.3 MB | SHA256 |
| Cell Model Passports | `model_list_latest`, `gene_identifiers_latest`, **`rnaseq_all_20250117.zip`** (approved large download) | 1.10 GB | SHA256 |
| CTRP v2 | **Raw replicates** (Zenodo 10.5281/zenodo.17981848; Mattson, Chen & Ideker; CC BY 4.0) | 824 MB | SHA256 + published MD5 ✔ |
| CTRP v2 | ORCESTRA PharmacoSet `CTRPv2.rds` (Zenodo 10.5281/zenodo.3598724; CC BY 4.0), cross-check | 43 MB | SHA256 + published MD5 ✔ |
| GEO | GSE25065, GSE20271 series matrices; GPL96 annotation | 38 MB | SHA256 |

Not used:
- **DepMap**: depmap.org shows a bot-verification page to scripts, and it was not circumvented.
- **The original CTD² CTRP archive**: its URL now redirects to the root of studycatalog.cancer.gov.

## 2. Datasets

| | GDSC2 r8.5 | CTRP v2 raw replicates | CMP RNA-seq |
|---|---|---|---|
| Records | 242,036 fitted curves | 12,470,175 viability points | 2,949,119 rows (breast models only) |
| Cell lines | 969 | 847 (5 unmapped: ASKA, HCC56, UCH1, "Unknown"; TT ambiguous; none breast) | 72 breast models with RNA-seq (of 82 CMP breast models) |
| Drugs | 295 IDs | 532 names | 41,148 Ensembl genes (union of sources) |
| Breast lines | 51 (all in CMP) | 40 (all mapped by exact model name) | 72 |
| Missing values | LN_IC50 0 %, AUC 0 % | response 0 % | 10.8 % of matrix cells (genes measured by only one sequencing centre; handled in Phase 3) |
| Duplicates | 0 line–drug pairs | n/a (replicates expected) | one source per model (Broad 68, Sanger 4) |

## 3. Drug coverage (breast lines with response **and** matched expression)

| Drug | Screen | Compound | Lines | Target | Min detectable \|ρ\| (α=.05, 80 %) |
|---|---|---|---|---|---|
| Paclitaxel | GDSC2 (DRUG_ID 1080) | same | **49** | ≥20 ✅ | 0.39 |
| Paclitaxel | CTRP v2 | same | **34** | ≥15 ✅ | 0.47 |
| Epirubicin | GDSC2 (DRUG_ID 1511) | same | **49** | ≥20 ✅ | 0.39 |
| Epirubicin | CTRP v2 | **doxorubicin (class proxy)** | **36** | ≥15 ✅ | 0.45 |

The only GDSC2 breast line lost to missing expression is YMB-1-E. All CTRP breast curves have 16 doses with 2 replicates. Doxorubicin is excluded: it has 0 GDSC2 records.

## 4. Cross-screen overlap: replication is **not** independent

| Drug | Shared lines | CTRP-only | GDSC2-only |
|---|---|---|---|
| Paclitaxel | 29 | 5 (KPL-1, ZR-75-1, HCC202, HCC1806, HMC-1-8) | 20 |
| Epirubicin / doxorubicin | 30 | 6 (as above + SK-BR-3) | 19 |

Expression for every line comes from the **same** CMP RNA-seq profile in both screens. Replication on shared lines therefore tests agreement between **response assays** (CellTiter-Glo in CTRP vs GDSC2's protocol), not biological independence. The CTRP-only subsets (5–6 lines) are too small for inference; they will be reported descriptively only. The protocol's threshold for a separate CTRP-only analysis was n ≥ 8, and it is not met.

## 5. Issues carried into Phase 3

1. **Anthracycline replication is cross-compound (decision needed).** CTRP v2 contains no epirubicin. The options are:
   - (a) Replicate GDSC2 epirubicin associations against CTRP **doxorubicin**, labelled "within-class, cross-compound replication" everywhere.
   - (b) Run no anthracycline replication.
   
   *Recommendation: (a).* The two drugs share mechanism and clinical use, and the label keeps the claim honest.
2. **Dose-range overlap.** GDSC2 paclitaxel was screened at 1e-5–0.1 µM (41/50 breast lines) and CTRP at 0.002–66 µM, which overlap over about 1.7 log10 units. Epirubicin (GDSC2 0.001–1 µM) vs doxorubicin (CTRP) overlap over about 2.7 log units. The common-range AUC will rest on few CTRP doses for paclitaxel. Rank-based replication of GDSC2 AUC against CTRP full-range AUC is a pre-specified secondary comparison. *Assumption at this stage:* CTRP `dose` is log10 µM. It was later confirmed on 2026-11-06 (`scripts/check_ctrp_dose_units.py`, `results/tables/ctrp_dose_unit_check.csv`): consecutive doses differ by exactly log10(2) in 99.2 % of 363,747 CTRP curves, matching CTRP's 2-fold dilution series (0 % match ln(2)), and the redistributors' code works in µM.
3. **Extrapolated LN_IC50.** 42 % of breast LN_IC50 values exceed the highest tested concentration for both drugs. AUC is co-primary (approved).
4. **Gene coverage differs by sequencing centre** (Broad 36,449 vs Sanger 41,144 genes). Phase 3 keeps genes measured in all included models. A sensitivity analysis drops the 4 Sanger-only models.

## 6. Clinical cohorts (from GEO series matrices)

| | GSE25065 | GSE20271 |
|---|---|---|
| Samples / platform | 198 / GPL96 | 178 / GPL96 |
| Specimen | pre-treatment FNA or core biopsy | pre-treatment FNA |
| pCR / RD / NA | 42 / 140 / 16 | 26 / 152 / 0 |
| Regimen | taxane → anthracycline; Taxol 106 (19 pCR / 73 RD / 14 NA), Taxotere 92 | T/FAC vs FAC (received: FAC 87 → 7 pCR; T/FAC 91 → 19 pCR). `preoperative treatment` also records FEC (epirubicin) regimens |
| Subtype info | ER, PR, HER2, PAM50 | ER, PR, HER2 |

**Interpretation limits (fixed before any expression is read):**
- Paclitaxel can be examined in GSE25065 Taxol-treated patients, at regimen level, and through the GSE20271 score × arm interaction, which is low-powered with 7 pCR events in the FAC arm.
- Every patient received an anthracycline, so **anthracycline analyses are regimen-level associations only**.

## 7. Go / no-go: **GO** for Phase 3

| Criterion | Result |
|---|---|
| ≥20 discovery lines per drug | ✅ 49 / 49 |
| ≥15 replication lines per drug | ✅ 34 (paclitaxel); 36 (doxorubicin as proxy for epirubicin) |
| ≥1 interpretable clinical cohort | ✅ 2, regimen-level |

Proceeding needs the owner's approval of the final selection (paclitaxel + epirubicin; CTRP paclitaxel + doxorubicin proxy).
