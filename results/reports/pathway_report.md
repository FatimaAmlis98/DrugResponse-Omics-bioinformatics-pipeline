# Phase 5: biological pathway analysis report

**Date:** 2026-11-03. **Status: COMPLETED.**
**Command:** `drugresponse-omics pathways` (`src/drugresponse_omics/pathway_analysis.py`).

The rules were committed before any pathway result existed (commit `98c3462`). Only discovery data were used: 49 GDSC2 breast lines and CMP expression.

## 1. Methods actually run
- **Gene sets:** MSigDB 2026.2.Hs, CC BY 4.0. Hallmark (50 sets) is primary; C2 Reactome (1,867) and C5 GO:BP (6,905) are secondary. KEGG was excluded for licensing reasons. Files are SHA256-registered in `data/manifest.csv`.
- **GSEA prerank** (GSEApy 1.3.2):
  - Gene score = mean(ρ_LN_IC50, ρ_AUC); positive NES means enrichment among **resistance**-associated genes.
  - Settings: set size 15–500, 1,000 permutations, seed 20261103.
  - Three rankings:
    - **primary:** the 5,000 genes tested in Phase 4;
    - **all_expressed:** 13,153 genes;
    - **tn_adjusted:** mean of the TN-adjusted partial ρ, over all expressed genes.
  - Secondary collections were run on the primary ranking only.
  - Ties: 1–4 % of genes share a score, because Spearman ρ takes discrete values at n = 49. GSEApy breaks ties arbitrarily (it warns about this).
- **Single-sample pathway scores:** within-sample percentile ranks over the 13,153 expressed genes; set score = mean member percentile − 0.5. These are correlated (Spearman) with LN_IC50 and AUC, with BH correction per collection, and adjusted for TN by partial Spearman. These scores are the pathway-level features carried into Phases 6–8.

## 2. Results (`results/tables/pathway_summary.csv`, `{paclitaxel,epirubicin}_pathways.csv`, `pathway_single_sample_associations.csv`, `candidate_processes.csv`)

### Prerank: number of sets at FDR < 0.25 (FDR < 0.05)

| Drug | Hallmark primary | Hallmark all expressed | Hallmark TN-adjusted | Reactome | GO:BP |
|---|---|---|---|---|---|
| Paclitaxel | 13 (4) of 47 | 21 (15) of 50 | 28 (20) of 50 | 3 (0) of 427 | 3 (0) of 2,016 |
| Epirubicin | 17 (8) of 47 | 37 (23) of 50 | 37 (25) of 50 | 19 (7) of 427 | 14 (0) of 2,016 |

The primary universe tests only 47 Hallmark sets: MYC_TARGETS_V1/V2 and PANCREAS_BETA_CELLS have fewer than 15 genes among the 5,000 most variable genes. **The variance filter tunes the gene-level analysis but removes proliferation sets from the pathway analysis**, which is why the all-expressed ranking is reported alongside.

### Paclitaxel
- **Sensitivity side (negative NES):** proliferation and growth programmes. G2M checkpoint (NES −2.30, FDR < 0.001), mTORC1 (−1.99, 0.009), E2F targets (−1.87, 0.012), mitotic spindle (−1.42, 0.16). In the all-expressed ranking, MYC targets V1/V2 also appear (NES −2.65 / −2.46, FDR < 0.001).
  - **Robust to subtype adjustment:** G2M −1.88, E2F −1.86, mTORC1 −2.28, all FDR ≤ 0.001.
  - This fits the mechanism of taxanes, which act on dividing cells.
- **Resistance side:** estrogen response early and late (NES 1.68 / 1.67, FDR 0.084 / 0.048), the luminal signal seen in Phase 4. It is attenuated but still FDR < 0.05 after TN adjustment.
- **Sign changes under TN adjustment:** EMT, TNFα/NF-κB and inflammatory response move from negative to positive NES (e.g. EMT: −1.26 → +1.85). These sets therefore track subtype composition and are not interpreted as drug biology.
- **Single-sample scores:** only Wnt/β-catenin reaches FDR < 0.10 (ρ_LN_IC50 = −0.43, FDR 0.095; partial ρ −0.35).

### Epirubicin
- **Resistance side:**
  - interferon-α and -γ response (NES 2.03 / 1.99, FDR ≤ 0.001);
  - estrogen response early/late (1.90 / 1.74);
  - apical surface (1.80);
  - **p53 pathway** (1.77, FDR 0.008);
  - ROS pathway and KRAS-DN.
  - All are stable or strengthened after TN adjustment.
  - Reactome and GO:BP add keratinization / cornified envelope and interferon signalling.
- **Sensitivity side:** oxidative phosphorylation (−1.60, FDR 0.098; TN-adjusted −1.74, 0.009), E2F targets (−1.52, 0.082), and Reactome translation (−2.08, 0.039).
- **Single-sample scores:** **p53 pathway** is the strongest single pathway association in the study (ρ_LN_IC50 = 0.47, FDR 0.031; ρ_AUC = 0.44, FDR 0.077; partial ρ 0.46, p = 0.001). Estrogen response early/late is at FDR 0.12.
- **Interpretation, not established here:** a higher p53-pathway transcriptional score in resistant lines could reflect p53-wild-type lines arresting rather than dying after DNA damage. TP53 mutation status was not analysed, so this is a hypothesis for later work.

### Named candidate processes (`candidate_processes.csv`; descriptive)
Apoptosis, DNA repair, G2M, E2F, mitotic spindle, p53, UPR, xenobiotic metabolism and estrogen response were all inspected. Notable results:
- **DNA repair:** not enriched for either drug, even though DNA damage is epirubicin's primary mechanism.
- **Xenobiotic metabolism:** enriched among epirubicin-resistance genes (NES 1.40, FDR 0.16; all-expressed 1.74, 0.004).
- **Microtubule organisation:** has no dedicated Hallmark set; mitotic spindle is reported above.

## 3. Cross-drug comparison and interpretation (`pathway_comparison.png`)
- Hallmark NES is correlated across drugs (Spearman ρ = 0.57 over 50 sets), and so are single-sample pathway ρ values (0.68).
- **A large part of the pathway signal is shared, not drug-specific:**
  - proliferation (G2M, E2F, MYC, mTORC1) tracks sensitivity to both drugs;
  - estrogen response tracks resistance to both.
- Hafner et al. 2016 (*Nat Methods* 13:521, doi 10.1038/nmeth.3853; added to the literature table as L39) showed that IC50/AUC-type metrics depend on cell division rate, creating artefactual biomarker associations. **The proliferation enrichment is therefore at least partly a property of the response metric.** Growth-rate-corrected (GR) metrics cannot be computed from GDSC2/CTRP summary data, because untreated growth rates are not provided. This is a limitation.
- **Drug-distinguishing pathways** (opposite sign or present for one drug only): epirubicin shows p53, interferon, xenobiotic metabolism and OXPHOS; paclitaxel shows mTORC1 (opposite sign for epirubicin: NES −1.99 vs +0.87). These are the more specific candidates.
- **No pathway result implies causality.** Enrichment shows that genes associated with response cluster in a pathway; it does not show that the pathway causes response.

## 4. Relevance to the primary hypothesis (H1)
The pathway level yields many more statistically supported associations than the gene level (e.g. epirubicin: 0 genes at FDR < 0.10 vs 8 Hallmark sets at FDR < 0.05). **This is not evidence for H1.** H1 concerns *reproducibility* across screens, and it is tested in Phases 6–7 with the pre-registered Δ statistic and random-set null. Stronger within-dataset enrichment can come from averaging alone, which is exactly what the random-set null controls for.

## 5. Figures
- `paclitaxel_pathway_dotplot`, `epirubicin_pathway_dotplot`: the top 12 sets by p per collection; NES on x, colour = −log10 FDR, black edge = FDR < 0.25, size = genes tested.
- `pathway_comparison`:
  - A. Hallmark NES, paclitaxel vs epirubicin.
  - B. Primary vs TN-adjusted NES.
  - C. Single-sample pathway ρ, paclitaxel vs epirubicin.

## 6. Tests
37 tests pass, including:
- GMT parsing;
- single-sample scores (rank-based, invariant to monotone transforms, size filter);
- prerank recovering a planted set and not flagging a null set.

A bug in the downloader found this phase was fixed and tested: gzip-encoded responses were wrongly flagged as incomplete.
