# Research gap and novelty assessment

**Date:** 2026-11-03. **Basis:** `docs/literature_review.md` (38 records; abstract-level evidence).

## 1. Which parts of the original proposal are not novel

| Proposed element | Prior work | Verdict |
|---|---|---|
| Expression–sensitivity correlation in GDSC/CTRP | Rees 2016; Iorio 2016 | Established |
| Breast-cancer expression biomarkers of paclitaxel response, replicated across screens | Safikhani 2017; 2022 meta-analysis preprint | Done, including breast screens |
| Training on cell lines and applying to neoadjuvant cohorts | COXEN 2007; Geeleher 2014; oncoPredict 2021 | Established, including breast |
| Showing that GDSC and CTRP/CCLE responses disagree | Haibe-Kains 2013 and follow-ups | Established |
| Response-metric harmonisation | Chen/Ideker 2026; DRS preprint 2026 | Active, recent |
| Leakage-aware ML evaluation | DrEval 2026 | Established |
| "Pathways are more reproducible than genes" | Stated in prior work (pathway activity more concordant across platforms; pathway models better for 14/24 CCLE drugs) | **Hypothesis already proposed**; a formal breast-specific test with a shared-line-aware design was not found |

**We will not claim to be "first"** for any of these. The project brings together existing algorithms; that is not a methodological novelty and will not be described as one.

## 2. Defensible gap (proposed)

> A **pre-registered, breast-cancer-specific, quantitative comparison of gene-level versus pathway-level reproducibility** of drug-response associations. It is tested under three conditions:
> 1. cross-screen replication (GDSC2 → CTRP v2) with **explicit accounting for shared cell lines and shared expression profiles**;
> 2. a systematic perturbation-based stability analysis (resampling, leave-one-line-out, response metric, filtering, subtype restriction);
> 3. **fixed-signature transport** to neoadjuvant cohorts, interpreted by regimen and not as drug-specific prediction.
>
> All of this is delivered as an open, configuration-driven Python workflow with a provenance manifest.

What is actually new is (a) the **joint, pre-specified quantification** of gene- versus pathway-level stability, which the literature asserts but does not test this way in breast, and (b) the **honest separation** of cross-screen replication from independent biological validation. Both are modest. This is a **reproducibility and resource contribution**, not a discovery of new biology.

## 3. Risks that could remove the contribution

1. **Sample size.** Breast panels in GDSC2 and CTRP are small (expected to be tens of lines). At n≈30, only |ρ|≳0.5 is detectable at α=0.05 with 80 % power, and genome-wide FDR control will leave few or no significant genes. *This is acceptable for the reproducibility question:* rank-based concordance and pathway-level analysis do not require individually significant genes. It is fatal, however, for any "biomarker discovery" framing.
2. **Replication that is not independent.** If most CTRP breast lines are also GDSC2 lines with the same DepMap expression, apparent replication partly measures agreement between response assays, not biology. Mitigations: report overlap; analyse CTRP-only lines separately (likely very few); use the Abbas-Aghababazadeh-style caveat.
3. **Clinical cohorts are combination regimens.** GSE25065 (T→A) cannot support drug-specific claims. In GSE20271, paclitaxel is the only drug that differs between arms. Doxorubicin is in every arm of both cohorts, so **no clinical cohort here can test a doxorubicin-specific signature.**
4. **Platform gap.** DepMap RNA-seq vs Affymetrix HG-U133A. Signatures must be scored within each cohort (rank-based), never by merging matrices.
5. **An existing close competitor** (2022 meta-analysis preprint) may already include CTRP and breast-specific analyses. Its full text was read on 2026-12-12 (see `docs/literature_review.md`).

## 4. Go / no-go

**Conditional GO** for the reframed question, if the Phase 2 audit meets the feasibility targets. **NO-GO** for the original framing ("discover novel breast-cancer drug-response biomarkers"), which the literature already covers and which the expected sample sizes cannot support.

The refined working title (provisional, to be revisited once results exist):

> *Gene- versus pathway-level reproducibility of breast cancer drug-response associations across pharmacogenomic screens and neoadjuvant cohorts: an open, provenance-tracked framework*

This changes the research question. **Approved by the project owner on 2026-11-03** (Part 7 of the project brief). Drug and dataset selection still requires approval after the Phase 2 audit.
