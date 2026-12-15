# Phase 7: robustness, stability and the gene-vs-pathway reproducibility test (H1)

**Date:** 2026-11-03. **Status: COMPLETED. Primary hypothesis H1: NOT SUPPORTED for either drug.**
**Command:** `drugresponse-omics robustness` (`src/drugresponse_omics/robustness.py`).

- **Pre-registration:** computational details were committed before running (`b5dd49b`). The H1 decision rule is unchanged from the original protocol §3.7.
- **What had already been seen:** the Phase 6 point estimates (r_gene > r_pathway). The amendment log says so.
- **Stability-score correction:** the null reference for the stability score was corrected *before* the real-data run, after the synthetic validation required by §3.8 failed (see §3).

Tables:
- `results/tables/h1_gene_vs_pathway_test.csv`
- `robustness_summary.csv`
- `biomarker_stability.csv`

Figures: `gene_vs_pathway_reproducibility`, `robustness_analysis`.

## 1. H1: are pathway-level associations more reproducible than gene-level associations?

- **Definitions:** r = Spearman correlation, across features, of discovery effects (GDSC2) vs CTRP ρ (full-range AUC, all CTRP lines). Δ = r_pathway(Hallmark, 50 sets) − r_gene(5,000 genes).
- **Inference:**
  - 2,000 bootstraps of cell lines (shared lines resampled jointly);
  - 200 draws of size-matched random gene sets.

| | Paclitaxel | Epirubicin → CTRP doxorubicin (within-class) |
|---|---|---|
| Lines: discovery / CTRP / shared | 49 / 34 / 29 | 49 / 36 / 30 |
| r_gene (95 % CI) | 0.630 (0.072 to 0.800) | 0.542 (−0.031 to 0.764) |
| r_pathway, Hallmark (95 % CI) | 0.494 (−0.161 to 0.793) | 0.463 (−0.212 to 0.813) |
| **Δ (95 % CI)** | **−0.136 (−0.448 to 0.173)** | **−0.079 (−0.344 to 0.277)** |
| Bootstrap fraction Δ > 0 | 0.25 | 0.44 |
| Random size-matched sets: median r (95th pct) | 0.612 (0.730) | 0.523 (0.674) |
| Fraction of random-set draws with r ≥ observed Hallmark r | 0.875 | 0.68 |
| Δ_null 95th percentile | 0.100 | 0.132 |
| **H1 supported** (CI > 0 and Δ > Δ_null q95) | **No** | **No** |

**Interpretation:**
1. Hallmark-level associations did **not** reproduce better than gene-level associations. The point estimates favour genes; the CIs include zero, so neither direction is established.
2. **Curated pathways replicated no better than random gene sets of the same size** (observed Hallmark r is below the median of random sets for both drugs). Whatever reproducibility pathway scores have here comes from averaging genes, not from pathway biology.
3. The bootstrap CIs for r are wide (r_gene for paclitaxel spans 0.07–0.80). **With 34–36 replication lines, reproducibility itself can only be estimated imprecisely.** This is a substantive limitation for any study at this scale.
4. This is a pre-registered **negative result** for the project's primary hypothesis, and it is reported as such.

**Exploratory observation (not pre-registered as a test; no inference):** in subtype-adjusted and TN-only analyses, Hallmark replication r exceeded gene r for both drugs:

| | Paclitaxel: Hallmark vs gene r | Epirubicin: Hallmark vs gene r |
|---|---|---|
| TN-adjusted partial | 0.594 vs 0.455 | 0.743 vs 0.427 |
| TN-only lines (24 disc / 17 CTRP) | 0.566 vs 0.462 | 0.766 vs 0.584 |

Non-TN lines show the reverse or no difference (paclitaxel 0.430 vs 0.486; epirubicin 0.209 vs 0.230). This *suggests* that pathway reproducibility may improve once between-subtype variance is removed. It needs a dedicated, pre-registered test in larger, subtype-balanced data before any claim can be made.

## 2. Robustness of the replication (gene level, signature)

| Perturbation | Paclitaxel | Epirubicin |
|---|---|---|
| Primary gene replication r | 0.630 | 0.542 |
| Discovery on LN_IC50 only / AUC only | 0.617 / 0.626 | 0.562 / 0.478 |
| CTRP GDSC2-shared-range AUC | 0.653 | 0.521 |
| Pearson instead of Spearman | 0.656 | 0.711 |
| Expression filter ≥10 % / ≥30 % / no variance filter | 0.621 / 0.643 / 0.609 | 0.531 / 0.552 / 0.537 |
| Leave-one-line-out: min to max r | 0.549 – 0.685 | 0.470 – 0.589 |
| TN-adjusted (partial ρ in both screens) | 0.455 | 0.427 |
| TN-only lines | 0.462 | 0.584 |
| Non-TN lines | 0.486 | 0.230 |

**Locked signature score vs CTRP AUC:**

| | Paclitaxel | Epirubicin → doxorubicin |
|---|---|---|
| All lines (Phase 6) | 0.64 | 0.61 |
| Adjusted for TN (partial ρ) | **0.476** (p = 0.005) | **0.436** (p = 0.009) |
| TN-only lines (n = 17) | 0.208 (p = 0.42) | 0.554 (p = 0.021) |
| Non-TN lines | 0.551 (p = 0.022, n = 17) | 0.423 (p = 0.071, n = 19) |

**Interpretation:**
- Gene-level replication is **robust to response metric, statistical method, expression filter and removal of any single line**.
- It is **attenuated but not removed by subtype adjustment**: about a quarter to a third of the signature–response association reflects TN vs non-TN differences.
- The paclitaxel signature does not replicate within TN lines (ρ 0.21, n = 17), only within non-TN lines. The anthracycline signature shows the opposite pattern.
- Subgroup n is small, so these subgroup contrasts are descriptive.

## 3. Feature stability (`biomarker_stability.csv`)

**Score definition:** the fraction of 1,000 discovery-line bootstraps in which a feature keeps its full-data sign **and** ranks in the top half by |effect|.

**Correction made before the real run.** The synthetic validation required by §3.8 showed that null features score ≈ 0.38, not the 0.25 originally assumed: bootstrap resamples are centred on the observed data. The null reference is therefore a response-permutation null (5 permutations × 200 bootstraps). The test `tests/test_robustness.py::test_stability_score_behaviour` checks that planted features exceed this null and noise features do not.

| | Paclitaxel | Epirubicin |
|---|---|---|
| Permutation-null median / 95th pct (genes) | 0.390 / 0.855 | 0.390 / 0.840 |
| Permutation-null median / 95th pct (Hallmark) | 0.400 / 0.815 | 0.407 / 0.866 |
| All 5,000 genes above null q95 | 8.6 % | 6.7 % |
| **Locked signature genes above null q95** | **100 %** (median score 0.992) | **100 %** (0.978) |
| All 50 Hallmark sets above null q95 | 18 % | 8 % |
| Top-10 Hallmark sets above null q95 | 90 % (median 0.867) | 40 % (median 0.818) |
| Leave-one-out top-50 gene Jaccard (median / min) | 0.754 / 0.493 | 0.786 / 0.538 |
| Leave-one-out top-10 Hallmark Jaccard (median / min) | 1.00 / 0.818 | 1.00 / 0.667 |
| Top-50 overlap with locked signature: Pearson / no variance filter | 0.449 / 0.408 | 0.351 / 0.515 |

**Within-discovery stability does not favour pathways either.** Locked signature genes are more stable than the top Hallmark sets, although the top-10 Hallmark membership is very stable to leave-one-out.

The signature's top-50 gene membership depends noticeably on analysis choices (Jaccard 0.35–0.52 under Pearson or without the variance filter). **Which genes form the signature is not robust; the signature's predictive direction is** (§2).

## 4. Overall conclusions from Phases 6–7
1. Cell-line drug-response associations discovered in GDSC2 breast lines **replicate in CTRP** at gene and signature level, robustly to many analysis choices. This is assay agreement on largely shared lines with identical expression profiles, not independent validation.
2. Part of the replication reflects **subtype composition**.
3. **The primary hypothesis was not supported.** Pathway-level associations were not more reproducible than gene-level associations, and curated pathways did not beat random gene sets. Precision at this scale is low.
4. Exploratory subtype-adjusted results suggest a possible pathway advantage within subtypes. That is a hypothesis for future work, not a finding.

## 5. Tests
44 tests pass. New tests cover:
- stability score behaviour and the permutation null (planted vs noise features);
- bootstrap mechanics (Δ = r_path − r_gene identity, shapes);
- effect agreement and Jaccard;
- the fast Spearman matrix against the reference implementation.
