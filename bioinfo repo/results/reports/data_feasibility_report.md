# Phase 2: dataset acquisition and feasibility audit (interim)

**Date:** 2026-11-03 (second pass, after the network allowlist change).
**Status: PARTIAL.** GDSC2, Cell Model Passports metadata and both GEO cohorts were acquired and audited. Expression and CTRP are not yet acquired, so **the go/no-go cannot be completed.**

Every number below comes from `scripts/preliminary_audit.py`, which reads files registered (with SHA256) in `data/manifest.csv`. Tables:
- `results/tables/gdsc2_drug_coverage_preliminary.csv`
- `results/tables/clinical_cohort_summary.csv`
- `results/tables/clinical_crosstabs.csv`

The attempt log is `results/reports/acquisition_attempts.csv`.

## 1. Acquisition status

| Dataset | Status |
|---|---|
| GDSC2 r8.5 fitted dose-response (21.3 MB), compounds, cell-line details | ✅ acquired |
| Cell Model Passports model list, gene identifiers | ✅ acquired |
| GSE25065, GSE20271 series matrices; GPL96 annotation | ✅ acquired (GPL96 URL corrected: `GPLnnn/`, not `GPL96nnn/`) |
| Cell Model Passports RNA-seq `rnaseq_all_20250117.zip` (1,097,983,591 bytes) | ⏸ **needs approval** (above the 1 GB threshold) |
| DepMap | ❌ depmap.org serves an interactive bot-verification page to scripted clients. Not circumvented. Replaced by Cell Model Passports RNA-seq (see §4) |
| CTRP v2 | ❌ `ctd2-data.nci.nih.gov` now answers HTTP 301 → `https://studycatalog.cancer.gov` (root), which the proxy blocks. The archive may have been retired or moved |

## 2. GDSC2 drug coverage (breast = GDSC `TCGA_DESC == "BRCA"`)

GDSC2 r8.5 contains 242,036 records, 969 cell lines and 295 drug IDs. **51 breast lines; all 51 are in Cell Model Passports** (tissue "Breast", cancer type "Breast Carcinoma"), each with a COSMIC ID, Broad `ACH-` ID and Cellosaurus RRID.

| Drug | GDSC2 DRUG_ID | Breast lines | …flagged with RNA-seq in CMP | % breast LN_IC50 above max tested conc. | Meets ≥20 target |
|---|---|---|---|---|---|
| **Paclitaxel** | 1080 | 50 | 49 | 42.0 % | ✅ |
| **Doxorubicin** | none | **0** | – | – | ❌ |
| Epirubicin | 1511 | 50 | 49 | 42.0 % | ✅ |
| Docetaxel | 1007 / 1819 | 51 / 38 | 50 / 38 | 66.7 % / 28.9 % | ✅ |
| Vinorelbine | 2048 | 50 | 49 | 46.0 % | ✅ |
| Gemcitabine | 1190 | 50 | 49 | 56.0 % | ✅ |
| Cisplatin | 1005 | 50 | 50 | 94.0 % | ✅ (but almost all extrapolated) |
| 5-Fluorouracil | 1073 | 51 | 50 | 90.2 % | ✅ (but almost all extrapolated) |

No duplicate breast records and no missing LN_IC50 for any listed drug. The "RNA-seq" column counts the CMP metadata flag only; actual expression matching awaits the RNA-seq file.

### Finding 1: doxorubicin fails feasibility
The GDSC compound annotation lists doxorubicin under DRUG_IDs 133 and 1386, but **neither ID has any record in the GDSC2 response table**. Doxorubicin was screened in GDSC1 only. GDSC1 uses a different assay protocol, so mixing it with GDSC2 would confound the design.

**Recommended replacement: epirubicin (DRUG_ID 1511).**
- Same class (anthracycline, topoisomerase II), 50 breast lines.
- The two clinical cohorts already mix the two anthracyclines: in GSE20271 the field `preoperative treatment` records FEC (epirubicin) regimens for many patients alongside FAC (doxorubicin).
- GSE25065 has no field for the specific anthracycline. The retrieved abstract says only "taxane and anthracycline-based", so which anthracycline was given is unknown from the data.

### Finding 2: response extrapolation
For paclitaxel and epirubicin, 42 % of breast LN_IC50 values lie **above the highest tested concentration**; these are model extrapolations. This is a known GDSC property, but it weakens LN_IC50 as a continuous outcome. **Recommendation:** make AUC (bounded to the tested range) **co-primary** with LN_IC50. This is decided now, on QC grounds and before any association is computed, so it is not *post hoc*. Recent harmonisation work (Chen *et al.* 2026, L25) also favours AUC-type metrics for cross-screen comparison.

## 3. Clinical cohorts (computed from GEO series matrices)

| | GSE25065 | GSE20271 |
|---|---|---|
| Samples | 198 | 178 |
| Platform | GPL96 (HG-U133A) | GPL96 (HG-U133A) |
| Specimen | Pre-treatment FNA or core biopsy | Pre-treatment FNA biopsy |
| pCR / RD / NA | 42 / 140 / 16 | 26 / 152 / 0 |
| Regimen | Taxane → anthracycline. Taxane type recorded: **Taxol (paclitaxel) 106**, Taxotere (docetaxel) 92 | Randomised T/FAC vs FAC. Treatment received: FAC 87 (pCR 7), **T/FAC 91 (pCR 19)**. 7 patients randomised to FAC received T/FAC |
| HER2 | 194 N / 2 P / 2 NA (HER2-negative trial) | 152 N / 26 P |
| ER (IHC) | 123 P / 74 N / 1 NA | 98 P / 80 N |
| Subtype | PAM50 provided (Basal 67, LumA 61, LumB 34, Normal 19, Her2 17) | not provided |

### Implications (decided before any expression is read)
- **Paclitaxel:**
  - GSE25065 restricted to Taxol-treated patients: 92 with a pCR/RD label, 19 pCR. Still a taxane+anthracycline sequence, so a regimen-level association.
  - GSE20271 arm contrast (score × arm interaction): the only analysis with any drug-specific leverage, and it is low-powered (7 pCR in FAC).
  - Analyse by **treatment received**, with intention-to-treat as a sensitivity analysis.
- **Anthracycline (epirubicin or doxorubicin):** every patient in both cohorts received an anthracycline, so **no drug-specific clinical analysis is possible**. Only regimen-level association can be reported.
- **Small numbers:** pCR events are 42 and 26. Adjusted models are limited to about 2–4 covariates (≥10 events per variable).

## 4. Proposed expression source change
- **Use Cell Model Passports `rnaseq_all_20250117`** in place of DepMap.
- It is a single, dated release, uniformly processed across Sanger and Broad sequencing, and keyed by the same `SIDM` model IDs GDSC uses.
- CTRP lines can be mapped through the CMP `BROAD_ID`/`RRID` columns.
- This needs the 1.1 GB download to be approved.

## 5. CTRP v2: options
1. Allow `studycatalog.cancer.gov` and retry. The redirect goes to the site root, so the file may no longer exist at the old path.
2. Allow `zenodo.org` and use the ORCESTRA/PharmacoDB CTRPv2 PharmacoSet. That is a reprocessed R object (needs R or rds parsing) with its own processing history.
3. Another public mirror, once verified.

Until one of these works, Phase 6 replication cannot run.

## 6. Go / no-go (interim)

| Criterion | Status |
|---|---|
| ≥20 GDSC2 breast lines per drug, with expression | Paclitaxel ✅ (50; expression pending). Doxorubicin ❌ (0). Epirubicin ✅ (50; pending) |
| ≥15 CTRP breast lines per drug | ⏸ CTRP not acquired |
| ≥1 interpretable clinical cohort | ✅ GSE25065 and GSE20271, at regimen level only |

**Decisions needed:**
1. Approve the 1.1 GB RNA-seq download.
2. Approve replacing doxorubicin with epirubicin.
3. Approve AUC as co-primary.
4. Choose a CTRP option.
