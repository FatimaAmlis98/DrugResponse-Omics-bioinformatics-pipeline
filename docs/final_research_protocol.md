# Research protocol (pre-registration draft v0.1)

**Status:** DRAFT, frozen only after (1) the Phase 2 audit runs on real data and (2) the user approves the drug and dataset selection. Any later change is recorded in §9 with its reason. Changes made after seeing results are labelled *post hoc*.

## 1. Questions
- **Q1.** Which baseline gene-expression features are associated with GDSC2 response (LN_IC50) to each selected drug in breast cancer cell lines?
- **Q2.** Do gene-level and pathway-level associations replicate in CTRP v2 (AUC), and is pathway-level reproducibility higher than gene-level reproducibility? This is the **primary hypothesis H1**.
- **Q3.** Is a fixed, cell-line-derived signature associated with pCR in neoadjuvant cohorts, interpreted at regimen level?

## 2. Data (subject to the Phase 2 audit)

| Role | Source | Measure |
|---|---|---|
| Discovery response | GDSC2 release 8.5 | LN_IC50 and AUC (co-primary; see §9) |
| Expression | Cell Model Passports `rnaseq_all_20250117` | log2(TPM+1), protein-coding |
| Replication response | CTRP v2 raw replicates | AUC recomputed on a common log-dose range |
| Clinical | GSE25065, GSE20271 (GPL96) | pCR vs RD; pre-treatment samples only |

**Breast definition:** source annotation (GDSC `TCGA_DESC=BRCA`; CTRP `ccle_primary_site=breast`) **and** DepMap `OncotreeLineage=Breast`. Disagreements are reported.

**Cell-line identity:** Sanger model ID → COSMIC ID → RRID → normalised name (flagged). All unmatched lines are reported.

## 3. Pre-specified analyses

### 3.1 Expression filtering (fit on discovery only)
Protein-coding genes with log2(TPM+1) ≥ 1 in ≥ 20 % of discovery breast lines, plus the top 5,000 by variance. The threshold is fixed here; the alternatives (≥10 %, ≥30 %, no variance filter) appear only in robustness.

### 3.2 Gene-level association (primary)
- Spearman ρ between expression and LN_IC50 for each gene, with a Fisher-z 95 % CI and n recorded.
- Benjamini–Hochberg FDR within each drug.
- Sign convention: ρ > 0 means higher expression goes with resistance.
- Significance: FDR < 0.10. A low yield is expected and will be reported as observed.

### 3.3 Subtype
Subtype labels come from published cell-line annotations, with the source recorded in Phase 3. Per-subtype n is reported. Partial Spearman adjusting for a basal vs luminal indicator is used only if each level has ≥ 8 lines. No other covariates are included.

### 3.4 Differential expression (secondary)
Groups are the **tertiles** of LN_IC50 (top vs bottom), Mann–Whitney U with BH correction. **Quartiles** are a pre-specified sensitivity cut. No other cut-offs are used.

### 3.5 Pathway level
- GSEApy prerank on the ρ-ranked list. MSigDB Hallmark is the primary collection; Reactome and GO BP are secondary. Collection versions are recorded.
- 1,000 permutations, seed `20261103`, FDR < 0.25 (GSEA convention).
- Additionally, per-line single-sample pathway scores (rank-based) correlated with response give a pathway-level ρ directly comparable to the gene-level ρ.

### 3.6 Replication (CTRP)
Signatures are locked before any CTRP data are read. The same ρ is computed in CTRP breast lines. Expected sign: GDSC LN_IC50 and CTRP AUC are both "higher = more resistant", and this is confirmed from the CTRP documentation in Phase 3.

Metrics:
- (a) sign concordance among discovery-significant features;
- (b) Spearman correlation of ρ_GDSC vs ρ_CTRP across all features;
- (c) the number of features with FDR < 0.10 in CTRP.

All metrics are computed on (i) all CTRP lines, (ii) shared lines, and (iii) CTRP-only lines (if n ≥ 8).

### 3.7 Gene vs pathway reproducibility (H1, primary)
- **Statistic:** Δ = r_pathway − r_gene. Here r is the Spearman correlation of discovery vs replication ρ across features, with pathway scores from 3.5 and genes from 3.2.
- **Inference:** a 95 % CI from 2,000 cell-line bootstrap resamples (resampling lines jointly in both screens for shared lines). A random-gene-set null, matched on set size, controls for the averaging effect.
- **H1 is supported** if the CI excludes 0 **and** Δ exceeds the 95th percentile of the random-set null.

### 3.8 Stability
- Bootstrap (B = 1,000), leave-one-line-out, response metric (LN_IC50 vs AUC), filtering thresholds, and subtype restriction.
- **Stability score** for each feature: the fraction of perturbations in which the sign matches the full-data ρ **and** |ρ| ≥ the median |ρ| of that run. It is reported only as a descriptive frequency, not as an established metric. Its behaviour is checked on synthetic data with a known signal.

### 3.9 Clinical transport
- **Signature:** the top 50 genes by |ρ| among FDR-passing genes, or among all genes if fewer than 50 pass. This rule is fixed now. The signature is locked before any GEO expression is read.
- **Score:** mean z-score of resistance genes minus mean z-score of sensitivity genes, computed within each cohort.
- **Analysis:**
  - Logistic regression of pCR on score, then score + ER status if n_events/variables ≥ 10.
  - AUROC with bootstrap CI and AUPRC.
  - Calibration only if a model is fitted.
- **GSE20271:** the paclitaxel signature is analysed by arm, and the score × arm interaction is the only analysis that bears on paclitaxel specificity. The doxorubicin signature can only be analysed as regimen-level association.
- **Comparators:** an oncoPredict-style ridge model trained on all GDSC2 breast lines, and a proliferation-only score, which is a known pCR correlate and acts as a negative-control baseline.

## 4. Optional ML (secondary, only after §3 is complete)
- Elastic Net and Random Forest, nested 5×5 CV with feature filtering inside folds.
- A naive mean baseline (following DrEval).
- Reported only as context.

## 5. Leakage rules
- CTRP and GEO data are not read by any discovery step; the code enforces this through separate stages.
- Preprocessing parameters are fit on discovery data only.
- No cut-off is chosen after looking at results.

## 6. Feasibility targets (Phase 2)
- ≥ 20 GDSC2 breast lines with matched expression per drug.
- ≥ 15 CTRP breast lines with matched expression per drug.
- ≥ 1 pre-treatment cohort with pCR labels.
- If a drug fails, it is replaced only from `config/drugs.yaml: alternatives`, chosen by coverage and clinical relevance, and only with user approval.

## 7. Reporting
- All results are reported, including null results.
- Effect sizes come with CIs.
- Lines excluded at each step are listed.

## 8. Software and seeds
Python 3.11, versions in `requirements-lock.txt`, seed `20261103`.

## 9. Amendments log
| Date | Change | Reason | Post hoc? |
|---|---|---|---|
| 2026-11-03 | Draft created | n/a | n/a |
| 2026-11-03 | Research question reframed to gene- vs pathway-level reproducibility (H1 primary); approved by the project owner | Phase 1 found gene-level discovery/replication already published | No (before any data) |
| 2026-11-03 | Expression source: Cell Model Passports `rnaseq_all_20250117` replaces DepMap | depmap.org blocks scripted download (bot verification); CMP is uniformly processed and keyed by GDSC model IDs. Approved by project owner | No (before any association) |
| 2026-11-03 | Drug: doxorubicin replaced by **epirubicin** (GDSC2 DRUG_ID 1511) | Doxorubicin has no GDSC2 response records (GDSC1 only). Approved by project owner | No |
| 2026-11-03 | Outcome: AUC made **co-primary** with LN_IC50 | 42 % of breast LN_IC50 values for paclitaxel and epirubicin exceed the highest tested concentration (extrapolated). Approved by project owner | No (decided on QC, before associations) |
| 2026-11-03 | CTRP source: raw replicates (Zenodo 10.5281/zenodo.17981848), AUC recomputed by this pipeline on a common log-dose range; ORCESTRA PSet (10.5281/zenodo.3598724) as cross-check | Original NCI CTD² archive URL retired (redirects to site root). Approved by project owner | No |
| 2026-11-03 | Epirubicin replication uses CTRP **doxorubicin** (CTRP has no epirubicin), reported everywhere as "within-class, cross-compound replication" | No epirubicin in CTRP v2. Approved by project owner | No |
| 2026-11-03 | Final drug/dataset selection approved: paclitaxel + epirubicin (GDSC2); CTRP paclitaxel + doxorubicin proxy; CMP RNA-seq; GSE25065, GSE20271 | Phase 2 audit passed | No |
| 2026-11-03 | §3.6 wording clarified: CTRP response **values** may be preprocessed (AUC computation, QC) before discovery is locked; no CTRP response is associated with expression until the discovery signature is locked. GEO **expression** is not read until Phase 8 | The Phase 2 audit necessarily read CTRP response records to count coverage; no association results exist | No |
| 2026-11-03 | §3.3 subtype source: Dai et al. 2017 Table 1 (PMC5665029); 3-level grouping Luminal (LA+LB) / HER2 (H) / TN (TNA+TNB); lines not in Dai labelled by nearest-centroid on ESR1, PGR, ERBB2, GATA3, KRT5, VIM trained on Dai-labelled lines (LOO accuracy 0.906; 7 of 49 discovery lines derived). Adjustment covariate for partial Spearman = TN vs non-TN (24 vs 25 lines, each ≥ 8). Approved by project owner (published table + derived fill-in) | No suitable labels in CMP; owner approved | No (fixed before any association computed) |
| 2026-11-03 | §3.2/§3.9 co-primary handling fixed before analysis: associations computed separately for LN_IC50 and AUC, each with its own BH-FDR. A gene is a **discovery hit** if FDR < 0.10 for either metric **and** ρ has the same sign for both. **Signature ranking score** = mean of ρ(LN_IC50) and ρ(AUC); signature = top 50 same-sign genes by \|score\| among hits (or among all same-sign genes if < 50 hits) | AUC made co-primary; a single ranking rule is needed for the locked signature | No (fixed before any association computed) |
| 2026-11-03 | Optional ML (§4) deferred until after §3.6–3.8 are complete, as the protocol requires | Order of operations | No |
| 2026-11-03 | §3.5 pathway details fixed before running: gene sets MSigDB 2026.2.Hs (CC BY 4.0) — Hallmark primary; C2 Reactome and C5 GO:BP secondary; KEGG excluded (licence). **Prerank** statistic = gene score mean(ρ_LN_IC50, ρ_AUC); primary universe = the 5,000 genes tested in §3.2; sensitivity universe = all 13,153 expressed genes (same Spearman method); sensitivity ranking = mean TN-adjusted partial ρ. GSEApy prerank, set size 15–500, 1,000 permutations, seed 20261103; FDR < 0.25 (GSEA convention) reported with FDR < 0.05. **Single-sample pathway score** (for §3.6–3.8): within-sample percentile rank of each expressed gene; set score = mean percentile of members (≥ 15 present) − 0.5; Spearman vs LN_IC50 and AUC with BH per collection. Named candidate processes (apoptosis, DNA repair, G2M, E2F, mitotic spindle, p53, UPR, xenobiotic metabolism, estrogen response) are reported descriptively, without additional tests | Needed to run §3.5 reproducibly; confounding seen in Phase 4 motivates the TN-adjusted sensitivity ranking | No (fixed before any pathway result) |
| 2026-11-03 | §3.6 replication details fixed before any CTRP–expression association: CTRP outcome = AUC over full CTRP range (primary), GDSC2-shared-range AUC (secondary); higher = resistant in both screens. **Discovery effect** of a feature = mean(ρ_LN_IC50, ρ_AUC). Gene features = 5,000 Phase 4 genes; pathway features = single-sample scores (Hallmark primary; Reactome, GO:BP secondary). Metrics per level: (a) sign concordance for discovery-supported features (genes: 50 locked signature genes; pathways: single-sample FDR < 0.25 for either metric, or the top 10 by \|effect\| if fewer than 10), with a one-sided binomial test vs 0.5; (b) Spearman r between discovery effect and CTRP ρ across all features at that level; (c) number of features with CTRP FDR < 0.10 (BH within drug × level × line set). Signature level: locked signature score (mean z of resistance genes − mean z of sensitivity genes, z within the CTRP line set) vs CTRP AUC, one-sided expectation ρ > 0. GSEA level: prerank of CTRP gene ρ over the same 5,000 genes; Spearman of Hallmark NES vs discovery NES. Line sets: all CTRP lines (primary), shared lines, CTRP-only lines (descriptive; n < 8). Epirubicin rows are labelled "within-class, cross-compound (CTRP doxorubicin)". Inference on Δ = r_pathway − r_gene is Phase 7 (§3.7) | Needed to run §3.6 reproducibly | No (fixed before any replication result) |
| 2026-11-03 | §3.7–3.8 computational details fixed before running (Phase 6 point estimates were already seen: r_gene > r_pathway; this amendment adds no new choice that could favour H1). **H1:** features = 5,000 Phase 4 genes vs 50 Hallmark single-sample scores; r = Spearman of discovery effect vs CTRP ρ (full-range AUC, all CTRP lines). Bootstrap: 2,000 resamples of the union of discovery and CTRP lines with replacement; each drawn line enters each screen it belongs to (shared lines resampled jointly); gene universe and gene-set definitions held fixed. Random-set null: 200 draws, each replacing every Hallmark set by a random set of the same size drawn from the 13,153 expressed genes; Δ_null = r_random − r_gene on the observed data. H1 supported only if the 95 % bootstrap CI of Δ excludes 0 **and** observed Δ > 95th percentile of Δ_null. Reactome/GO:BP: point estimates only. **Stability** (B = 1,000 discovery-line bootstraps): stability score per feature = fraction of resamples with the same sign as the full-data effect **and** \|effect\| ≥ that resample's median \|effect\|; compared between genes (5,000) and Hallmark sets (50). Leave-one-line-out (49 runs): top-50 overlap (Jaccard) and min/max effect. Alternative method: Pearson on the same data. Filtering alternatives: ≥ 10 %, ≥ 30 %, and no variance filter (top-50 overlap with the locked signature). Subtype restriction: TN-only and non-TN discovery; CTRP replication within the same group if n ≥ 8; TN-adjusted (partial) replication of the signature score. Seeds derived from 20261103 | Needed to run §3.7–3.8 reproducibly | No (H1 decision rule unchanged from §3.7) |
| 2026-11-03 | Stability-score null corrected **before running on real data**: the synthetic validation required by §3.8 showed that null features score ≈ 0.38, not the assumed 0.25 (bootstrap is centred on observed data). The null reference is now a response-permutation null (5 permutations × 200 bootstraps, pooled over features) per drug and level; "stable" = score above its 95th percentile | Score validation on synthetic data, as the protocol requires | No (detected on synthetic data, not on results) |
| 2026-11-03 | §3.9 details fixed **before any GEO expression value is read** (only series-matrix headers were read in Phase 2). (1) Code verifies the SHA256 lock of `locked_signatures.csv` against `signature_lock.json` and refuses to run otherwise. (2) Expression: GPL96 probes mapping to exactly one gene; probe with highest within-cohort mean kept per gene; values log2-transformed if the cohort maximum > 100. (3) Signature score = mean z(resistance genes) − mean z(sensitivity genes), z within cohort (or within the analysed subset); genes matched by HGNC symbol; coverage reported. (4) Outcome pCR = 1 vs RD = 0; samples with missing response excluded. (5) Primary statistic: AUROC of **−score** for pCR (AUROC > 0.5 means the cell-line resistance direction holds), bootstrap 95 % CI (2,000), AUPRC with prevalence; logistic regression pCR ~ z(score); ER-adjusted model pCR ~ z(score) + ER only if events ≥ 10 per variable. (6) Analyses: GSE25065 all; GSE25065 Taxol-treated subset (paclitaxel signature, regimen-level); GSE25065 ER+ / ER− strata; GSE20271 all; GSE20271 by treatment received with score × arm interaction (paclitaxel only); intention-to-treat arm as sensitivity. (7) Comparators: (a) proliferation score = rank-based single-sample HALLMARK_G2M_CHECKPOINT score; (b) ridge regression of discovery LN_IC50 on genes shared with GPL96, z-scored within cell lines and within cohort, α chosen by 5-fold CV on cell lines only, predicted LN_IC50 used as a resistance score. (8) Calibration is not assessed: no model is transported on the probability scale. | Needed to run §3.9 reproducibly; prevents tuning on clinical data | No (fixed before any clinical expression is read) |
| 2026-11-06 | Verification only, no analysis change: CTRP `dose` units confirmed as log10 µM (dilution spacing equals log10(2) in 99.2 % of curves; redistributors' code uses µM). All results unchanged | Closes an assumption noted in Phases 2–3 | No |
| 2026-12-14 | Sensitivity analysis added for H1: gene side recomputed from all expressed genes (same universe as the Hallmark scores and the random-set null), with its own random stream; output `h1_sensitivity_matched_universe.csv`. Not part of the decision rule; primary results unchanged. Disclosure added to Methods: the protocol is version-controlled in this repository, not externally registered, and the §3.7–3.8 H1 details were fixed after Phase 6 point estimates were seen | External review: genes (top 5,000 by variance) and pathways (all 13,153 expressed genes) were built from different gene pools, which could favour genes | **Yes** (after primary results) |
