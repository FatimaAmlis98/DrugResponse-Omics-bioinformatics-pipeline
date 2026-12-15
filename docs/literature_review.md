# Literature and software review: Phase 1

**Search date:** 2026-11-03. **Records reviewed:** 38, plus two added later (L39, L40). They are tabulated in
[`results/tables/literature_comparison.csv`](../results/tables/literature_comparison.csv), with IDs L01–L40.

## 0. How this review was done, and its limits

- Searches ran through a web-search service. **Publisher, PubMed, bioRxiv and GEO pages could not be opened directly**, because the execution environment's network policy blocks those hosts. Each record therefore comes from search-result abstracts, PubMed/PMC index entries, repository records or package documentation. The `verification` column states which of these was used.
- **No full text was read.** Methods and numbers quoted below are what the abstracts report. They should be checked against the full papers before being relied on.
- DOIs are given only when a retrieved record showed them. Five records have no DOI (L04, L08, L12, L31, L33). Titles marked `[descriptive; exact title not retrieved]` are paraphrases and **must not be cited as titles**.
- Search terms covered every term listed in the project brief: breast cancer drug-sensitivity biomarkers, paclitaxel and doxorubicin resistance transcriptomics, GDSC/CTRP breast pharmacogenomics, cross-dataset reproducibility, clinical transportability, chemotherapy-response prediction, and the named tools (MOMLIN, PDDRNet-MH, DrEval).

## 1. Data resources (L09–L11, L19, L28, L31, L32)

- **GDSC** (Yang 2013, L32; Iorio 2016, L09). Sanger's screen; GDSC2 IC50s come from a multilevel dose-response model (Vis 2016, L31). Release 8.5 (October 2023) re-fitted 39 GDSC2 compounds.
- **CTRP v2** (Seashore-Ludlow 2015, L11; Rees 2016, L10). 481 compounds across about 820–860 lines, reported as area under the dose-response curve. Rees *et al.* correlated basal expression with sensitivity, which is essentially our primary analysis applied pan-cancer.
- **Breast-specific panel precedent:** Daemen 2013 (L19) modelled about 70 breast lines against 90 compounds and found transcriptional subtype drove response predictors for about 25 % of compounds. Subtype must therefore be handled explicitly.
- **CCLE/DepMap** (Ghandi 2019, L28) supplies RNA-seq expression for both screens. Because both screens draw expression from the same source, a GDSC2-vs-CTRP comparison shares expression measurements and largely the same cell lines (see §4).

## 2. Cross-screen reproducibility (L04, L05, L17, L22–L26)

- Haibe-Kains 2013 (L04) and the follow-up assessment (L05) found that **expression agrees across screens, but drug-response measurements often do not**. About 8 of 15 shared drugs were inconsistent between CGP/GDSC and CCLE. The GDSC/CCLE investigators disputed parts of this.
- Xia 2022 (L22) and the IMPROVE benchmark (L23) show that within-study cross-validation overestimates cross-study performance, and that the viability assay limits transfer.
- Two 2026 papers make response harmonisation itself a research topic. Chen/Ideker (L25) report that **AUC fitted on a truncated common dose range** gives the best cross-platform agreement. The Aittokallio-group preprint (L26) proposes a Drug Response Score. **Consequence for us:** GDSC2 LN_IC50 and CTRP AUC must not be treated as interchangeable. The cross-screen comparison should use rank-based effect directions, and a harmonised AUC should be a robustness arm.
- Abbas-Aghababazadeh, Xu & Haibe-Kains (L17) show that **shared molecular profiles across studies violate the independence assumptions of meta-analysis**. This applies directly to GDSC2/CTRP replication.

## 3. Closest competitors on gene-level biomarker reproducibility (L16, L18)

- **Safikhani 2017 (L16)** meta-analysed CCLE and GDSC expression-response associations and validated them in independent **breast** screens (GRAY, UHN). One validated (isoform) biomarker was for **paclitaxel**.
- **The 2022 meta-analysis preprint (L18)** extends this to seven screens, including the breast-specific GRAY and UHNBreast screens, and reports thousands of putative robust transcriptomic biomarkers.
  - *Update 2026-11-06 (abstract re-read via Europe PMC; full text blocked by bioRxiv):* Smirnov et al. also report that biomarkers lie closer than random to drug targets in a pathway co-membership network, but that this functional proximity does **not** predict cross-study reproducibility. They report ODC1 as predictive of neoadjuvant paclitaxel response in two breast cohorts. This is the closest prior work to our H1, though it tests pathway proximity of single genes, not pathway-aggregated features against a random-set null.
  - *Update 2026-12-12 (full text of v1 read; no journal version found in bioRxiv or Europe PMC):*
    - **Pathways and reproducibility.** Two analyses, both at single-gene level. (i) Reactome co-membership distance to the drug target did not differ between biomarkers that did and did not validate in meta-analysis (Wilcoxon p = 0.24). (ii) Cancer Gene Census, Hallmark-union and Cancer Functional Event genes were enriched for biomarkers (OR 8.94, 3.10, 2.51) but not for validating biomarkers (OR 1.06, 1.1, 1.20; p = 0.5, 0.05, 0.08). Neither aggregates genes into pathway scores or uses a size-matched random-set null, so our H1 test remains distinct; the conclusions agree.
    - **ODC1 and paclitaxel.** Clinical cohorts: MAQC-II (n = 278; paclitaxel + FAC; pCR 20 %) and Hatzis et al. (n = 478 HER2−; sequential taxane then anthracycline). AUROC 0.73 and 0.71; ODC1 higher in responders. ODC1 correlates with TNBC status but stays predictive within receptor-defined subgroups and after PAM50 adjustment (p = 0.021 Hatzis; p = 7.7 × 10⁻⁵ MAQC-II). **Overlap:** the Hatzis cohort (GSE25066) contains our GSE25065 patients. Both cohorts are combination regimens, so drug specificity is untested there too.
    - **Other.** Response metric was AAC on harmonised concentration ranges; inference by adaptive permutation and bootstrap with fixed- or random-effects models chosen by a heterogeneity test; roughly half of single-study associations failed to validate in meta-analysis.
- **Implication:** "Find gene-expression biomarkers of paclitaxel response and check that they replicate across screens" **is not novel**. Our gene-level work is a necessary building block, not the contribution.

## 4. Cell-line-to-patient transport (L02, L12–L15, L27, L29, L30, L33)

- **COXEN** (Lee 2007, L33) and **Geeleher 2014 / pRRophetic / IDWAS / oncoPredict** (L12–L15) established training on cell lines and applying the result to pre-treatment tumour expression, including breast neoadjuvant cohorts. oncoPredict is the natural comparator for any clinical-transport claim.
- **PDDRNet-MH** (L02, 2025 preprint) ranks drug-patient pairs on a multiplex network spanning breast cell lines and TCGA BRCA. Its benchmark numbers could not be retrieved.
- **Precily** (L27) uses pathway activity as model input for transport.
- **Transportability caveats:** Celligner (L29) and Jiang 2016 (L30) show that cell lines match tumours only partly, and how well varies by lineage. In breast, PAM50 subtypes are only partly recovered in cell lines.

## 5. Clinical cohorts and pCR prediction (L01, L07, L08, L20, L34)

- **GSE25065** (Hatzis 2011, L07) is the 198-patient validation cohort of a HER2-negative trial with **sequential taxane → anthracycline** chemotherapy. A secondary table reports 42 pCR, 140 RD and 16 missing. These counts must be re-derived from GEO.
- **GSE20271** (Tabchy 2010, L08) comes from a randomised trial of **paclitaxel→FAC vs FAC**. Secondary sources disagree on the GEO sample count (74 vs 152 vs other subsets), so it must be counted from the series matrix. The two arms differ by the presence of paclitaxel, which offers a limited drug-specific contrast for paclitaxel only. Doxorubicin is in both arms.
- **Expected performance:** pCR prediction is intrinsically hard (Popovici 2010, L34). Strong multi-omic models reach external AUC about 0.87 (Sammut 2022, L20), and MOMLIN (L01) reports 0.989 on a single cohort without replication. A cell-line-derived single-drug signature should be expected to do far worse than these, and a null result is plausible.

## 6. Evaluation methodology (L03, L21, L22)

- **DrEval (L03, Nature Communications 2026)** documents six recurring failure modes: non-reproducible models, data leakage, pseudoreplication, biased metrics, missing ablations and inconsistent viability data. It also shows deep models barely beat naive mean-effect baselines. **We adopt its leakage-aware splits and naive baselines** for the optional machine-learning arm rather than competing with it.
- NCI-DREAM (L21) found that expression was the best single data type in breast cell lines, and that pathway information helped.

## 7. Drug-specific breast resistance studies (L35, L36)

These are mostly **acquired-resistance isogenic models** (e.g. MCF-7/ADR for doxorubicin; paclitaxel-resistant TNBC derivatives) analysed with DEG and hub-gene methods without independent validation. They answer a different question from baseline expression across a panel. They are useful only as a source of candidate genes for **post hoc** comparison, never for selecting biomarkers.

## 8. Existing software

| Tool | Language | Overlap with DrugResponse-Omics |
|---|---|---|
| PharmacoGx / PharmacoDB / ORCESTRA (L06, L24) | R / web | Harmonisation, sensitivity summaries, biomarker tests across screens |
| pRRophetic / oncoPredict (L13, L15) | R | Cell-line → patient transport |
| drevalpy / nf-core drugresponseeval (L03) | Python / Nextflow | Leakage-aware prediction benchmarking |
| Pharmacogenomics_Screens_Harmonization (L25) | Python (GitHub) | Response-metric harmonisation |
| GSEApy (L37) | Python | Enrichment (dependency) |

No tool found packages, in one configuration-driven Python workflow, all of the following:
1. breast-restricted discovery
2. shared-cell-line-aware cross-screen replication
3. a pre-registered quantitative **gene-level vs pathway-level** reproducibility comparison
4. a perturbation-based stability analysis
5. fixed-signature transport to regimen-annotated clinical cohorts.

This is an *absence of evidence* from a search with limited access, not proof of novelty.

## 9. Named items from the brief

- **MOMLIN (2024)**: patient-level multi-omic classifier on one 147-patient breast cohort. It does not compete with cell-line discovery.
- **PDDRNet-MH (2025)**: preprint; network ranking for breast patients. Partial overlap on transport.
- **DrEval (2026)**: prediction-benchmark hygiene. Adopted as methodology, not a competitor for biomarker reproducibility.

## References

Full metadata for every record is in `results/tables/literature_comparison.csv`. Bibliographic metadata was checked against Crossref, PubMed and Europe PMC (`scripts/verify_references.py`, `results/tables/reference_verification.csv`).
