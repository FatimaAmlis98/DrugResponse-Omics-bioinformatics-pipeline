# DrugResponse-Omics

[![tests](https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline/actions/workflows/tests.yml/badge.svg)](https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline/actions/workflows/tests.yml)

An open, provenance-tracked and pre-registered Python workflow for breast cancer drug-response association analysis. It covers discovery in GDSC2, cross-screen replication in CTRP v2, a gene- versus pathway-level reproducibility test, and fixed-signature transport to neoadjuvant clinical cohorts.

> **Status (2026-11-03):** all phases (0–12) complete: analysis, workflow, tests, CI and a manuscript **draft** (`manuscript/`, not submitted). Version 0.1.0.dev0, research software. Results below come from `results/reports/pipeline_summary.md`, which is generated from the result tables.

## Research question and headline results
The literature review (`docs/literature_review.md`, 40 records) found that gene-level drug-response biomarkers and their cross-screen replication have already been studied in breast cancer (e.g. Safikhani et al. 2017). This project therefore tests a narrower, pre-registered question: **are pathway-level associations more reproducible across screens than gene-level associations?** It also asks whether cell-line signatures carry over to patients. See `docs/research_gap_assessment.md` and `docs/final_research_protocol.md`.

| Question | Result |
|---|---|
| Discovery (49 GDSC2 breast lines) | Paclitaxel: 14 genes at FDR < 0.10. Epirubicin: none. Signatures are partly subtype-driven: luminal lines are more resistant. |
| Cross-screen replication (CTRP; 29–30 of 34–36 lines shared) | Locked 50-gene signatures replicate: ρ = 0.64 (paclitaxel), 0.61 (epirubicin → CTRP doxorubicin, within-class). This is assay agreement, not independent validation. |
| **H1: pathways more reproducible than genes** | **Not supported.** Δ = −0.14 (95 % CI −0.45 to 0.17) and −0.08 (−0.34 to 0.28). Curated Hallmark sets replicated no better than size-matched random gene sets. |
| Clinical transport (GSE25065, GSE20271) | The paclitaxel signature is associated with pCR (AUROC 0.65 / 0.68), but this is largely explained by ER status (ER-adjusted OR CIs include 1). The epirubicin signature is null. A proliferation score did as well or better. Regimen-level associations only. |

## Pipeline
```
acquire ─► audit ─► preprocess ─► discover ─► pathways ─► validate ─► robustness ─► clinical ─► report
(manifest,  (feasibility) (QC, CTRP AUC) (lock)              (CTRP)      (H1)      (lock verified)
 SHA256)
```
- **Data:** GDSC2 r8.5, Cell Model Passports RNA-seq (2025-01-17), CTRP v2 raw replicates (Zenodo), GEO GSE25065 / GSE20271 (GPL96), MSigDB 2026.2, Dai et al. 2017 subtypes. See `docs/data_sources.md`. Raw data are **not** redistributed.
- **Safeguards:**
  - every file registered with SHA256;
  - rules pre-registered and committed before each analysis (`docs/reproducibility.md`);
  - discovery never reads CTRP or GEO;
  - signatures SHA256-locked and verified before clinical data are read.

## Quick start
```bash
cd "bioinfo repo"
python3.11 -m venv .venv && .venv/bin/pip install -e ".[dev,workflow]"
.venv/bin/pytest -q                                   # synthetic tests, no downloads
.venv/bin/drugresponse-omics acquire --allow-large    # ~2 GB of downloads
.venv/bin/snakemake -s workflows/Snakefile --cores 4 --configfile config/project.yaml
```
Individual stages:
```bash
.venv/bin/drugresponse-omics {audit,preprocess,discover,pathways,validate,robustness,clinical,report}
```
More detail: `docs/installation.md`, `docs/tutorial.md`, `docs/methodology.md`, `docs/reproducibility.md`.

## Outputs
- **`results/tables/`:** coverage, mapping, QC, biomarkers, pathways, replication, H1 test, robustness, stability and clinical tables.
- **`results/figures/`:** PNG + PDF, each with a provenance footer.
- **`results/reports/` and `docs/`:** one report per phase, the literature review, gap assessment and protocol.

## Layout
```
config/                  project, drug and dataset configuration
data/                    raw/processed/external (git-ignored) + manifest.csv
src/drugresponse_omics/  package (acquisition … clinical_validation, reporting, cli)
workflows/Snakefile      end-to-end workflow
tests/                   49 tests on SYNTHETIC data
docs/  results/  scripts/  manuscript/
```

## Known limitations
- **Small panels.** 49 discovery and 34–36 replication lines, so reproducibility estimates are imprecise.
- **Replication is not independent.** Lines and expression profiles are largely shared between GDSC2 and CTRP.
- **Epirubicin replication is cross-compound** (CTRP has no epirubicin).
- **Proliferation confounds the response metrics.** IC50/AUC-type metrics depend on cell division rate (Hafner 2016), and growth-rate metrics could not be computed.
- **The clinical cohorts can't isolate drugs.** They received combination regimens, so no drug-specific inference is possible. Clinical associations are confounded by ER status.
- **Some code is breast-specific:** subtype annotation and clinical column mappings.

## Citation and licence
Code: MIT (`LICENSE`). Data keep their own terms. Cite via `CITATION.cff`. No peer-reviewed article exists yet. Contributions: `CONTRIBUTING.md`.
