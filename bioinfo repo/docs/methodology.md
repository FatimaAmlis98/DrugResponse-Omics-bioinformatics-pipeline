# Methodology

This summarises the methods as **actually executed**. The binding plan, with its dated amendment log, is `docs/final_research_protocol.md`. Phase reports in `results/reports/` and `docs/` give the details and results.

## Design
A three-stage design: **discovery** in GDSC2 breast cancer cell lines, **cross-screen replication** in CTRP v2, and **fixed-signature transport** to two neoadjuvant breast cancer cohorts.
- **Primary hypothesis (H1):** associations summarised at pathway level are more reproducible across screens than gene-level associations.
- **Pre-registration:** all analysis rules were committed before the corresponding analysis.

## Data and identifiers (Phases 2–3)
- **Discovery response:** GDSC2 r8.5 fitted LN_IC50 and AUC, which are co-primary because 42 % of breast LN_IC50 values exceed the highest tested concentration.
  - Drugs: paclitaxel (DRUG_ID 1080) and epirubicin (1511). Epirubicin replaces doxorubicin, which has no GDSC2 records.
- **Breast lines:** GDSC `TCGA_DESC = BRCA` and Cell Model Passports (CMP) tissue "Breast".
- **Expression:** CMP `rnaseq_all_20250117`.
  - **Scale:** the `rsem_tpm` column is verified to be log2(TPM+1) (per-model sum of 2^x−1 ≈ 1e6).
  - **Source:** one sequencing source per model (Broad preferred, then Sanger).
  - **Genes:** with an HGNC symbol, protein-coding (proxy: RefSeq `NM_`), and complete in all 72 breast models (18,828 genes).
- **CTRP:**
  - Raw replicate viabilities (Zenodo 17981848); cell lines mapped to CMP model IDs by exact name → CCLE-ID prefix → synonym.
  - AUC = normalised trapezoidal area of mean viability over log10 dose (higher = more resistant), on the full CTRP range (primary) and on the range shared with GDSC2 (secondary).
  - Epirubicin is replicated against CTRP **doxorubicin** (within-class, cross-compound).
- **QC:** robust-z (3 scaled MAD) flags on sample expression metrics and responses. Flagged items are reported, not removed. No flagged expression model was in the analysis sets.

## Discovery (Phase 4)
- **Lines:** 49 GDSC2 breast lines.
- **Genes:** log2(TPM+1) ≥ 1 in ≥ 20 % of lines (13,153 genes), then the 5,000 most variable.
- **Associations:** Spearman ρ with LN_IC50 and with AUC, each with a Fisher-z/Bonett–Wright 95 % CI and BH-FDR. Discovery hit = FDR < 0.10 for either metric with the same sign for both.
- **Subtype:** Dai et al. 2017 Table 1 (42/49 lines); a nearest-centroid classifier on six marker genes for the other 7 (leave-one-out accuracy 0.906). Grouping: Luminal / HER2 / TN.
- **Subtype adjustment:** partial Spearman (rank residuals) adjusting for TN vs non-TN.
- **Secondary DE:** Mann–Whitney resistant vs sensitive, using LN_IC50 tertiles (primary cut) and quartiles (sensitivity cut).
- **Signature:** top 50 same-sign genes by |mean(ρ_LN_IC50, ρ_AUC)| among hits, or among all same-sign genes if fewer than 50 hits. Locked by SHA256.

## Pathways (Phase 5)
- **Gene sets:** MSigDB 2026.2: Hallmark (primary), Reactome and GO:BP.
- **GSEA:** GSEApy 1.3.2 prerank of the gene score; set size 15–500; 1,000 permutations.
  - Rankings: the 5,000-gene universe (primary), all 13,153 expressed genes, and TN-adjusted partial ρ.
- **Single-sample scores:** rank-based (mean within-sample percentile of members − 0.5), correlated with response.

## Replication (Phase 6)
For gene and pathway features, three metrics:
- (a) sign concordance of discovery-supported features (one-sided binomial test);
- (b) Spearman r between discovery effects and CTRP ρ across all features;
- (c) CTRP FDR < 0.10 counts.

Also computed:
- **Signature score:** mean z of resistance genes − mean z of sensitivity genes, vs CTRP AUC.
- **GSEA:** NES correlation between discovery and CTRP.

Line sets: all CTRP lines (primary), shared lines, and CTRP-only lines (n < 8; descriptive).

## H1 and robustness (Phase 7)
- **H1 statistic:** Δ = r_pathway(Hallmark) − r_gene.
  - CI from 2,000 bootstraps of the union of lines (shared lines resampled jointly).
  - Null: 200 draws of size-matched random gene sets.
  - Decision rule: H1 supported only if the CI excludes 0 **and** Δ > the 95th percentile of the random-set Δ null.
- **Stability score:** the fraction of 1,000 discovery bootstraps in which a feature keeps its sign and stays in the top half by |effect|. It is judged against a response-permutation null, because the naive null (0.25) was shown to be wrong on synthetic data.
- **Other robustness checks:** leave-one-line-out; LN_IC50-only and AUC-only discovery; shared-range CTRP AUC; Pearson instead of Spearman; alternative expression filters; TN-only, non-TN and TN-adjusted analyses.

## Clinical transport (Phase 8)
- **Cohorts:** GSE25065 and GSE20271 (GPL96, pre-treatment).
- **Expression:** single-gene probes, highest-mean probe per gene; log2 where needed.
- **Score:** the locked signature score, z-scored within each cohort or subset.
- **Statistics:**
  - AUROC of −score for pCR (bootstrap CI) and AUPRC;
  - logistic OR per SD, with ER adjustment where events ≥ 10 per variable;
  - ER strata, the Taxol-treated subset, arms of GSE20271, and the score × T/FAC interaction.
- **Comparators:** a G2M proliferation score, and a ridge model trained on cell-line LN_IC50 with α chosen by cell-line CV.
- **Interpretation:** regimen-level association only.

## Software
Python 3.11, versions in `requirements-lock.txt`; Snakemake workflow; 49 tests on synthetic data; CI via GitHub Actions. Seed 20261103.
