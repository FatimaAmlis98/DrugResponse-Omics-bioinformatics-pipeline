# Phase 8: clinical cohort evaluation (fixed-signature transport)

**Date:** 2026-11-03. **Status: COMPLETED.**
**Command:** `drugresponse-omics clinical` (`src/drugresponse_omics/clinical_validation.py`).

> **Scope of claims.** Both cohorts received **combination neoadjuvant chemotherapy containing an anthracycline and (mostly) a taxane**. Every result below is therefore:
> - a **regimen-level association** between a cell-line-derived score and pathological complete response (pCR);
> - **not** a drug-specific prediction;
> - **not** clinical validation.
>
> No treatment recommendation follows from these results.

## 1. Safeguards actually applied
- **Analysis plan fixed first:** details were pre-registered before any GEO expression value was read (commit `598e7d5`). Phase 2 had read only series-matrix headers (sample characteristics).
- **Lock verified:** the code recomputed the SHA256 of the locked signatures (`080e5a7e…`) and matched it to `signature_lock.json` **before** loading expression. Execution would have stopped otherwise; `tests/test_clinical.py` tests tamper detection.
- **Nothing fitted on clinical data for prediction.** Signatures, gene weights and the ridge comparator came from cell lines only. Only descriptive logistic models were fitted in the cohorts.

## 2. Cohorts (confirmed from GEO series matrices)

| | GSE25065 | GSE20271 |
|---|---|---|
| Samples / platform | 198 / GPL96 (HG-U133A) | 178 / GPL96 |
| Specimen | pre-treatment FNA or core biopsy | pre-treatment FNA |
| Regimen | taxane → anthracycline (Taxol 106, Taxotere 92); HER2-negative trial | randomised T/FAC vs FAC; FEC also recorded |
| Analysable pCR / RD | 42 / 140 (16 missing excluded) | 26 / 152 |
| Expression handling | already log2 (max 21.0) | log2 applied (raw max 31,169) |
| Genes after single-gene probe collapse | 12,502 | 12,502 |
| Signature genes matched | paclitaxel 39/50; epirubicin 34/50 | same |

Missing signature genes (11 and 16) are not represented on HG-U133A by a single-gene probe.

### GSE20271 checked against the trial publication (2026-11-06)
Every GEO count used here matches Tabchy et al. 2010 (Clin Cancer Res 16:5351; Table 1 of PMC4181852): 178 analysed cases; 91 T/FAC and 87 FAC received; pCR 19 and 7; ER+ 98 and ER− 80; HER2-overexpressed 26 (`results/tables/gse20271_publication_check.csv`, `scripts/check_gse20271_publication.py`). The paper explains the attrition from 273 randomised patients: 36 were excluded for eligibility violations, 204 aspirates yielded usable RNA, and 5 arrays failed QC.

The paper also reports benchmarks in the same 178 patients:
- its dedicated 30-gene predictor (DLDA-30): AUC 0.711 (T/FAC) and 0.584 (FAC);
- a clinical nomogram (age, tumour size, grade, ER): AUC 0.89 (T/FAC) and 0.82 (FAC).

## 3. Results (`results/tables/clinical_validation.csv`)

AUROC is for pCR using **−score**, so AUROC > 0.5 means "lower cell-line resistance score → more pCR", the direction expected from cell lines. CIs come from 2,000 bootstraps. OR is per SD of score; OR < 1 means a higher resistance score goes with less pCR.

### Paclitaxel signature

| Cohort / subset | n (pCR) | AUROC (95 % CI) | Unadjusted OR (p) | ER-adjusted OR (95 % CI; p) | Score vs ER, AUROC |
|---|---|---|---|---|---|
| GSE25065 all | 182 (42) | **0.653 (0.559–0.744)** | 0.57 (0.003) | **0.65 (0.42–1.02; p = 0.060)** | **0.845** |
| GSE25065 Taxol-treated | 92 (19) | 0.617 (0.491–0.739) | 0.72 (0.22) | not fitted (19 events < 20) | 0.791 |
| GSE25065 ER+ | 113 (19) | 0.604 (0.468–0.735) | 0.74 (0.22) | — | — |
| GSE25065 ER− | 68 (23) | 0.594 (0.447–0.732) | 0.64 (0.12) | — | — |
| GSE20271 all | 178 (26) | **0.675 (0.575–0.771)** | 0.56 (0.010) | **0.72 (0.43–1.19; p = 0.19)** | **0.799** |
| GSE20271 T/FAC received | 91 (19) | 0.690 (0.573–0.795) | 0.48 (0.014) | — | — |
| GSE20271 FAC received | 87 (7) | 0.625 (0.381–0.835) | 0.71 (0.39) | — | — |
| GSE20271 ER+ / ER− | 98 (7) / 80 (19) | 0.617 / 0.582 (both CIs include 0.5) | — | — | — |
| **Score × T/FAC interaction** (received / ITT) | 178 (26) | — | interaction OR 0.62 (p = 0.33) / 0.75 (p = 0.56) | — | — |

### Epirubicin signature (all patients received an anthracycline)

| Cohort / subset | n (pCR) | AUROC (95 % CI) | ER-adjusted OR (p) |
|---|---|---|---|
| GSE25065 all | 182 (42) | 0.548 (0.440–0.652) | 0.83 (0.30) |
| GSE25065 ER+ / ER− | 113 / 68 | 0.598 / 0.507 | — |
| GSE20271 all | 178 (26) | 0.555 (0.453–0.655) | 1.00 (0.99) |
| GSE20271 ER− | 80 (19) | 0.429 (0.293–0.571) | — |

### Comparators (same cohorts and subsets)

| | GSE25065 all | GSE25065 ER+ | GSE20271 all | GSE20271 T/FAC |
|---|---|---|---|---|
| Proliferation (G2M) score | **0.756** (0.660–0.840) | **0.804** | 0.600 | 0.621 |
| Ridge comparator, paclitaxel-trained | 0.688 | 0.664 | 0.675 | 0.721 |
| Ridge comparator, epirubicin-trained | 0.698 | 0.684 | 0.650 | — |
| **Locked paclitaxel signature** | 0.653 | 0.604 | 0.675 | 0.690 |

Ridge comparator details (`clinical_ridge_comparator.csv`): trained on 49 GDSC2 lines with 3,577 genes shared with GPL96. α was chosen by 5-fold CV on cell lines: 702 for paclitaxel, and 1e5 for epirubicin, which is the **upper bound of the pre-specified grid**. The epirubicin ridge model is therefore heavily shrunk, close to a correlation-weighted gene sum. It was not re-tuned, because widening the grid after seeing clinical results would be tuning on clinical data.

## 4. Interpretation
1. **Paclitaxel:**
   - The locked cell-line signature is associated with pCR in the expected direction in both cohorts (AUROC 0.65 and 0.68).
   - **The association is largely explained by ER status.** The score separates ER+ from ER− tumours (AUROC 0.80–0.85). After ER adjustment the OR moves toward 1, and its CI includes 1 in both cohorts. Within ER strata, no AUROC CI excludes 0.5.
   - This is the confounding predicted in Phase 4: the signature contains ER-pathway genes, and ER-positive tumours have lower pCR rates.
2. **No paclitaxel-specific evidence.** In the randomised GSE20271 trial, the signature's association with pCR did not differ significantly between the T/FAC and FAC arms. The interaction test has low power (7 pCR events in the FAC arm).
3. **Epirubicin signature: no association** with pCR in either cohort.
4. **Simple comparators perform as well or better.** A proliferation (G2M) score, a known pCR correlate, reaches AUROC 0.76 in GSE25065 and 0.80 within ER+ tumours. The cell-line signature adds no demonstrable value beyond ER status and proliferation in these cohorts.
5. **Calibration** was not assessed: no model was transported on the probability scale.

## 5. Suitability of the cohorts and better alternatives
- The cohorts are **adequate for regimen-level association** (pre-treatment samples, pCR labels, ER status, one platform).
- They are **unsuitable for drug-specific validation**: every patient received an anthracycline, and only GSE20271 contrasts a taxane, with low power.
- **Better designs**, not identified or evaluated here:
  - cohorts with single-agent or randomised taxane-vs-non-taxane arms and more events;
  - patient-derived xenograft drug screens;
  - window-of-opportunity studies.

## 6. Figure
`results/figures/clinical_signature_performance.{png,pdf}`:
- A. AUROC forest plot for all subsets and scores.
- B, C. Signature scores by ER status and response in GSE25065.

## 7. Tests
47 tests pass. New ones cover lock tamper detection, series-matrix parsing, probe collapse with log detection, and AUROC/OR orientation.
