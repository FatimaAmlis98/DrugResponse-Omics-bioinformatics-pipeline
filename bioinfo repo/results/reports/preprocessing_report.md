# Phase 3: preprocessing and harmonisation report

**Date:** 2026-11-03. **Status: PASSED.**
**Command:** `drugresponse-omics preprocess` (`src/drugresponse_omics/preprocess_stage.py`).

All numbers below are copied from the following tables:
- `results/tables/preprocessing_summary.csv`
- `expression_qc.csv`
- `response_qc.csv`
- `metric_concordance.csv`

Processed inputs are in `data/processed/` (git-ignored; re-creatable from `data/raw/` with the command above).

## 1. Identifier harmonisation
- **Cell lines:** all keyed by Cell Model Passports `model_id` (SIDM…), which carries COSMIC IDs, Broad `ACH-` IDs and Cellosaurus RRIDs (`results/tables/cell_line_mapping.csv`).
  - GDSC2 lines use `SANGER_MODEL_ID` directly.
  - CTRP names are mapped in tiers: exact model name → CCLE ID prefix → synonym. This stops tumour lines matching their matched-normal `-BL` lines.
  - All 40 CTRP breast lines matched on exact model name. 5 CTRP lines (none breast) are unmatched or ambiguous and are kept in the mapping table.
- **Compounds** (`results/tables/drug_mapping.csv`):
  - Paclitaxel = GDSC2 DRUG_ID 1080. ID 11 exists in the annotation but has 0 GDSC2 records.
  - Epirubicin = GDSC2 1511.
  - CTRP `paclitaxel` (same compound) and CTRP `doxorubicin`, a within-class, cross-compound proxy for epirubicin (approved).
- **Genes:** Ensembl IDs annotated with HGNC symbols from CMP `gene_identifiers_latest`.

## 2. Expression (Cell Model Passports `rnaseq_all_20250117`)

| Step | Genes |
|---|---|
| Input (union of Broad and Sanger) | 41,148 |
| With CMP annotation and HGNC symbol | 37,090 |
| Protein-coding proxy (RefSeq `NM_`) | 18,858 |
| Measured in all 72 breast models | 18,828 |
| Unique HGNC symbols | 18,828 |

- **Models:** 72 breast models with RNA-seq (Broad 68, Sanger 4, Broad preferred).
- **Scale (bug found and fixed):** the CMP column named `rsem_tpm` already contains **log2(TPM+1)**. Evidence:
  - the median per-model sum of 2^x−1 is 982,760 (≈1e6, the defining TPM total);
  - GAPDH ≈ 11.8.
  
  The first run applied log2 a second time, which gave a maximum of 4.03. The pipeline now detects the input scale per sequencing source and stops with an error if neither interpretation sums to ~1e6. Unit tests cover both scales. The final matrix maximum is 15.34 log2(TPM+1).
- **No abundance or variance filter is applied here.** That filter is fitted on discovery lines only, in Phase 4 (protocol §3.1).
- **Sample QC** flags a model if it is more than 3 scaled MADs from the median on any of: genes detected (log2 ≥ 1), median expression, or median Spearman ρ to the other models. **6 models are flagged:** SUM-185PE, SUM-149PT, Hs-274-T, Hs-742-T, SUM-44PE and SUM-102PT (only 7,076 genes detected). **None of them is in the GDSC2 discovery set or the CTRP replication set**, so no analysis is affected. The flags are retained in `expression_qc.csv`.

## 3. Drug response

### GDSC2 (discovery; 49 breast lines, identical for both drugs)

| | Paclitaxel | Epirubicin |
|---|---|---|
| Lines | 49 | 49 |
| LN_IC50 above ln(max tested conc.) | 20 (41 %) | 21 (43 %) |
| Spearman ρ, LN_IC50 vs AUC | 0.907 | 0.831 |
| Robust-z outliers (\|z\| > 3, flagged only) | LN_IC50: 2; AUC: 1 | LN_IC50: 1; AUC: 1 |

Direction check: LN_IC50 and AUC are strongly positively correlated, so **higher = more resistant for both**, as assumed in the protocol.

### CTRP v2 (replication; AUC computed by this pipeline)
- **Method:** replicate viabilities are averaged per dose, then a normalised trapezoidal AUC is taken over log10 dose. The result is mean viability, where higher means more resistant. It is computed over the full CTRP range and over the dose range shared with GDSC2.

| | Paclitaxel | Doxorubicin (epirubicin proxy) |
|---|---|---|
| Lines | 34 | 36 |
| Doses per curve (median) | 16 | 16 |
| Shared log10 µM range with GDSC2 | −2.70 … −1.00 | −2.70 … 0.00 |
| CTRP doses in shared range (median) | 6 | 10 |
| Median replicate Spearman ρ | **0.623** | 0.947 |
| ρ, full-range vs shared-range AUC | 0.915 | 0.876 |
| Robust-z outliers | 0 | 1 (shared-range AUC) |

**Concern: CTRP paclitaxel replicates agree much less well** (median ρ 0.62, minimum 0.09) than doxorubicin (0.95). A likely explanation is the flat, plateaued viability curves typical of taxanes, where rank agreement between replicates is low even when both replicates are similar in level. This is not verified. It makes the paclitaxel replication outcome noisier and will be reported as a limitation. No curves were removed: there is no pre-registered threshold, and choosing one now would be data-driven.

**Dose units (verified):** CTRP `dose` is log10 µM. This was an assumption at the time of this report; it was confirmed on 2026-11-06 (`scripts/check_ctrp_dose_units.py`, `results/tables/ctrp_dose_unit_check.csv`): consecutive doses differ by exactly log10(2) in 99.2 % of 363,747 CTRP curves, matching CTRP's 2-fold dilution series (0 % match ln(2)), and the redistributors' code works in µM. The shared-range analysis depends on it.

## 4. Clinical data
- Only the **GPL96 probe → gene map** was built: 22,283 probes, of which 19,933 map to a single gene and 18,956 have a symbol among the retained RNA-seq genes.
- **No GEO expression values were read**, in line with the pre-registration: the signature must be locked before Phase 8.

## 5. Figures
- `results/figures/expression_distribution.{png,pdf}`:
  - A. Per-model log2(TPM+1) distributions (72 models, 18,828 genes).
  - B. Sample QC: genes detected vs median correlation to other models, coloured by sequencing source, with QC-flagged models circled.
- `results/figures/drug_response_distribution.{png,pdf}`: one row per drug, showing GDSC2 LN_IC50 (with ln max tested concentration), GDSC2 AUC, and CTRP AUC (full vs GDSC2-shared range).

Both figures carry a provenance footer naming the source release and software version.

## 6. Tests
25 unit tests pass (`pytest -q`), and `ruff check` passes. New tests cover:
- scale detection, including that values are never double-logged;
- normalised AUC and range restriction;
- CTRP AUC direction and replicate agreement;
- the gene-filter cascade;
- probe mapping;
- the QC outlier flag;
- metric concordance.

## 7. Carried into Phase 4
- Fit the expression abundance and variance filter on the 49 discovery lines only.
- Subtype annotation for the cell lines is still needed. A published source must be chosen and cited before the subtype analysis (protocol §3.3), and none has been selected yet.
