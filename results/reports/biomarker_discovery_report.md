# Phase 4: primary biomarker discovery report

**Date:** 2026-11-03. **Status: COMPLETED.** The primary analysis ran as pre-registered. Results are modest: **14 FDR-significant genes for paclitaxel and none for epirubicin.**
**Command:** `drugresponse-omics discover` (`src/drugresponse_omics/biomarker_discovery.py`).

The analysis rules were committed and pushed **before** any association was computed (commit `dab0620`, "Pre-register subtype source and discovery rules before association analysis").

Only discovery data were read: GDSC2 responses, CMP expression and subtype labels. **No CTRP or GEO data were used.**

## 1. Inputs
- **Lines:** 49 GDSC2 breast lines with expression; the same 49 for both drugs.
- **Subtypes** (`results/tables/cell_line_subtypes.csv`):
  - Luminal 15, HER2 10, TN 24.
  - 42 labels come from Dai et al. 2017 Table 1; 7 are derived by nearest centroid on ESR1, PGR, ERBB2, GATA3, KRT5 and VIM. Leave-one-out accuracy is 0.906 on the 53 Dai-labelled breast models with RNA-seq.
- **Genes:** 18,828 → 13,153 expressed (log2(TPM+1) ≥ 1 in ≥ 20 % of discovery lines) → **5,000 most variable tested.** The filter was fitted on discovery lines only.

## 2. Gene-level associations (`results/tables/{paclitaxel,epirubicin}_biomarkers.csv`, `biomarker_summary.csv`)

| | Paclitaxel | Epirubicin |
|---|---|---|
| Genes with FDR < 0.10, LN_IC50 / AUC | 6 / 13 | 0 / 0 |
| Genes with FDR < 0.05, LN_IC50 / AUC | 5 / 0 | 0 / 0 |
| Minimum FDR, LN_IC50 / AUC | 0.037 / 0.067 | 0.108 / 0.544 |
| **Discovery hits** (FDR < 0.10 either metric, same sign) | **14** (10 resistance, 4 sensitivity) | **0** |
| Max \|ρ\|, LN_IC50 / AUC | 0.58 / 0.57 | 0.57 / 0.52 |
| Spearman of ρ(LN_IC50) vs ρ(AUC) across genes | 0.95 | 0.85 |

Sign convention: ρ > 0 means higher expression goes with higher LN_IC50/AUC, i.e. **resistance**.

**Paclitaxel hits:**
- Resistance: CUEDC1 (ρ_LN_IC50 = 0.58, FDR 0.037), SNF8 (0.57, 0.037), GDF15 (0.55, 0.048), HIST4H4 (0.55, 0.048), CCDC170, NPEPL1, BCAS4, SYP, CCDC159 and one other (full list in the table).
- Sensitivity: FUT11 (ρ = −0.57, FDR 0.037), SLC6A9, PPIF and one other.

**Epirubicin:** no gene reaches FDR < 0.10. The top gene, HSPA1B (ρ 0.57, FDR 0.108 for LN_IC50; FDR 0.55 for AUC), is visibly driven by two triple-negative lines with low expression and low LN_IC50 (`gene_response_correlations.png`).

**Interpretation:** the observed effect sizes (|ρ| ≈ 0.5–0.58) sit at the detection limit for n = 49 (minimum detectable |ρ| = 0.39 at nominal α = 0.05; much larger after correcting for 5,000 tests). These are **candidate associations, not validated biomarkers.**

## 3. Subtype analysis

**Response differs by subtype** (`results/tables/response_by_subtype.csv`):

| Drug, metric | Median Luminal / HER2 / TN | Kruskal–Wallis p | Luminal vs TN, MWU p |
|---|---|---|---|
| Paclitaxel LN_IC50 | −2.06 / −3.29 / −3.05 | 0.045 | 0.012 |
| Paclitaxel AUC | 0.913 / 0.853 / 0.848 | 0.031 | 0.009 |
| Epirubicin LN_IC50 | 0.24 / −0.11 / −0.47 | 0.10 | 0.042 |
| Epirubicin AUC | 0.849 / 0.799 / 0.836 | 0.22 | 0.15 |

These are nominal p-values. Luminal lines tend to be more resistant in vitro, most clearly for paclitaxel.

**Consequences:**
- The paclitaxel signature contains ER-pathway genes (ESR1, TFF1, AGR3, CCDC170, BCAS4); the epirubicin signature contains ESR1 and KRT18. **Part of each signature reflects luminal-vs-TN differences rather than drug-specific biology.**
- **Partial Spearman adjusting for TN vs non-TN:** all of the top 50 genes keep their sign; median \|ρ\| falls from 0.46 to 0.41 (paclitaxel) and from 0.42 to 0.39 (epirubicin). **No gene reaches FDR < 0.10 after adjustment** for either drug.
- The adjustment is coarse (binary, with HER2 grouped with luminal), so residual subtype confounding cannot be excluded.
- **Implication for Phase 8:** ER-positive tumours have lower pCR rates in patients, so an ER-correlated signature could show apparent clinical association through ER status alone. The pre-registered ER-adjusted model is therefore essential, and the unadjusted association will not be interpreted alone.

## 4. Differential expression (secondary)
- Resistant vs sensitive tertiles (16 vs 16 lines) and the quartile sensitivity cut (12 vs 12), Mann–Whitney with BH correction.
- **No gene reaches FDR < 0.10 for either drug or either cut.** This is consistent with the correlation analysis having more power than dichotomised comparisons.

## 5. Locked signatures (`results/tables/locked_signatures.csv`, `signature_lock.json`)
- **Selection:** fewer than 50 discovery hits for both drugs, so the pre-registered fallback applied: the **top 50 same-sign genes by \|mean(ρ_LN_IC50, ρ_AUC)\|**.
  - Paclitaxel: 41 resistance + 9 sensitivity genes; 14 are discovery hits.
  - Epirubicin: 44 resistance + 6 sensitivity genes; none is a discovery hit.
- **Lock:** SHA256 of (drug, gene, direction) = `080e5a7eefffa003727c88d2e50575f341ba21f221b290340c419a17c6a5b9de`. The first run (15:11Z) and every later re-run produced this same digest. The recorded `locked_utc` is 15:12:08Z because a figure-layout re-run rewrote the timestamp before lock immutability was added in Phase 9. The lock now keeps its timestamp and refuses a changed signature.
- **These signatures are now fixed for Phase 6 (CTRP) and Phase 8 (GEO).** Most of their genes did not pass FDR, so they should be understood as *ranked candidate sets*, not significant biomarker panels. This is especially true for epirubicin.

## 6. Figures (PNG + PDF, provenance footer)
- `paclitaxel_volcano`, `epirubicin_volcano`: ρ vs −log10 p for LN_IC50 and AUC; FDR < 0.10 genes coloured and the top 8 labelled.
- `biomarker_heatmap`: z-scored expression of each locked signature across discovery lines ordered by LN_IC50, with a subtype colour bar.
- `gene_response_correlations`: the top 4 genes per drug against LN_IC50, coloured by subtype.

## 7. Deviations and notes
- The project brief names `doxorubicin_biomarkers.csv`. The file is **`epirubicin_biomarkers.csv`**, because doxorubicin has no GDSC2 data (approved substitution).
- Optional machine learning is deferred until after replication and robustness (§3.6–3.8), as the protocol requires.
- **Not done:** gene-level confidence intervals for partial correlations; per-subtype correlations within the HER2 group (n = 10 is too small).

## 8. Tests
33 tests pass:
- statistics checked against scipy and statsmodels (Spearman, BH, Mann–Whitney; partial Spearman removes a planted confounder);
- planted-signal recovery and the signature fallback rule;
- tertile grouping.
