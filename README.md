# DrugResponse-Omics

[![CI](https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11 | 3.12](https://img.shields.io/badge/python-3.11%20%7C%203.12-blue.svg)](pyproject.toml)

An open, provenance-tracked and protocol-driven Python workflow for breast cancer drug-response association analysis. It covers discovery in GDSC2, cross-screen replication in CTRP v2, a gene- versus pathway-level reproducibility test, and fixed-signature transport to neoadjuvant clinical cohorts.

> **Status (2026-11-03):** all analysis phases complete, with workflow, tests and CI. Version 0.1.0.dev0, research software. Results below come from `results/reports/pipeline_summary.md`, which is generated from the result tables.

## Research question and headline results
The literature review (`docs/literature_review.md`, 40 records) found that gene-level drug-response biomarkers and their cross-screen replication have already been studied in breast cancer (e.g. Safikhani et al. 2017). This project therefore tests a narrower question, fixed in a written protocol: **are pathway-level associations more reproducible across screens than gene-level associations?** It also asks whether cell-line signatures carry over to patients. See `docs/research_gap_assessment.md` and `docs/final_research_protocol.md`.

| Question | Result |
|---|---|
| Discovery (49 GDSC2 breast lines) | Paclitaxel: 14 genes at FDR < 0.10. Epirubicin: none. Signatures are partly subtype-driven: luminal lines are more resistant. |
| Cross-screen replication (CTRP; 29–30 of 34–36 lines shared) | Locked 50-gene signatures replicate: ρ = 0.64 (paclitaxel), 0.61 (epirubicin → CTRP doxorubicin, within-class). This is assay agreement, not independent validation. |
| **H1: pathways more reproducible than genes** | **Not supported.** Δ = −0.14 (95 % CI −0.45 to 0.17) and −0.08 (−0.34 to 0.28). Curated Hallmark sets replicated no better than size-matched random gene sets. |
| Clinical transport (GSE25065, GSE20271) | The paclitaxel signature is associated with pCR (AUROC 0.65 / 0.68), but this is largely explained by ER status (ER-adjusted OR CIs include 1). The epirubicin signature is null. A proliferation score did as well or better. Regimen-level associations only. |

The headline result is a **pre-specified negative**: the curated-pathway advantage the project set out to test did not hold. Reporting it plainly, with confidence intervals and confounder checks, is the point.

## What this project demonstrates
- **Computational biology:** RNA-seq expression processing and QC; drug-response biomarker discovery in GDSC2; MSigDB Hallmark pathway enrichment (GSEA); cross-screen replication (GDSC2 → CTRP v2); transport of locked signatures to neoadjuvant clinical cohorts (GEO).
- **Statistics & study design:** a hypothesis fixed in a written protocol *before* each analysis; bootstrap confidence intervals; FDR control; size-matched random-set null for the pathway test; ER-status/subtype confounding checks; honest reporting of a null result.
- **Reproducible-research engineering:** an end-to-end Snakemake workflow; pinned environments (`uv.lock`, `requirements-lock.txt`); SHA256 provenance on every input and a provenance footer on every figure; enforced information barriers (discovery never reads validation data; signatures are SHA256-locked and verified before any clinical data are read); 51 tests on synthetic data and CI across Python 3.11 / 3.12.
- **Scientific communication:** per-phase reports, a 40-record literature review and gap assessment, and publication-quality figures (`results/`).

## Pipeline
```
acquire ─► audit ─► preprocess ─► discover ─► pathways ─► validate ─► robustness ─► clinical ─► report
(manifest,  (feasibility) (QC, CTRP AUC) (lock)              (CTRP)      (H1)      (lock verified)
 SHA256)
```
- **Data:** GDSC2 r8.5, Cell Model Passports RNA-seq (2025-01-17), CTRP v2 raw replicates (Zenodo), GEO GSE25065 / GSE20271 (GPL96), MSigDB 2026.2, Dai et al. 2017 subtypes. See `docs/data_sources.md`. Raw data are **not** redistributed; see [`NOTICE`](NOTICE) for the terms that apply to them.
- **Safeguards:**
  - every file registered with SHA256;
  - analysis rules written in a version-controlled protocol and committed before each analysis (`docs/reproducibility.md`; not externally registered);
  - discovery never reads CTRP or GEO;
  - signatures SHA256-locked and verified before clinical data are read.

## Quick start
```bash
git clone https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline.git
cd DrugResponse-Omics-bioinformatics-pipeline
uv sync --extra dev --extra workflow                 # Python 3.11 + locked versions (uv.lock)
uv run pytest -q                                     # synthetic tests, no downloads
uv run drugresponse-omics acquire --allow-large      # ~2 GB of downloads
uv run snakemake -s workflows/Snakefile --cores 4 --configfile config/project.yaml
```
Individual stages:
```bash
uv run drugresponse-omics {audit,preprocess,discover,pathways,validate,robustness,clinical,report}
```
Without [uv](https://docs.astral.sh/uv/), or to reinstall the exact environment that produced the reported results (`requirements-lock.txt`), see `docs/installation.md`.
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
tests/                   51 tests on SYNTHETIC data
docs/  results/  scripts/
```

## Known limitations
- **Small panels.** 49 discovery and 34–36 replication lines, so reproducibility estimates are imprecise.
- **Replication is not independent.** Lines and expression profiles are largely shared between GDSC2 and CTRP.
- **Epirubicin replication is cross-compound** (CTRP has no epirubicin).
- **Proliferation confounds the response metrics.** IC50/AUC-type metrics depend on cell division rate (Hafner 2016), and growth-rate metrics could not be computed.
- **The clinical cohorts can't isolate drugs.** They received combination regimens, so no drug-specific inference is possible. Clinical associations are confounded by ER status.
- **Some code is breast-specific:** subtype annotation and clinical column mappings.

## Citation and licence
Code: MIT (`LICENSE`). Data keep their own terms; `cell_line_subtypes.csv` contains Dai et al. 2017 labels (CC BY-NC 4.0) and Cell Model Passports values (see `docs/data_sources.md`). Cite via `CITATION.cff` (GitHub shows a "Cite this repository" button); tagged releases can be archived on Zenodo with a DOI (`.zenodo.json`). No peer-reviewed article exists yet. Contributions: `CONTRIBUTING.md`.

## Related projects
Until 2026-11-15 this repository also held three unrelated projects. Each now has its own repository, with its full commit history:

| Project | Repository |
|---|---|
| **ComboTrans**: translational evidence assessment for preclinical cancer drug combinations | [FatimaAmlis98/combotrans](https://github.com/FatimaAmlis98/combotrans) |
| **Drug Memory Atlas**: persistence of drug-induced cell states after drug withdrawal | [FatimaAmlis98/drug-memory-atlas](https://github.com/FatimaAmlis98/drug-memory-atlas) |
| **stressnet pilot study**: basal vs acquired H2O2 resistance in the yeast GI network | [FatimaAmlis98/pilot-study](https://github.com/FatimaAmlis98/pilot-study) |

DrugResponse-Omics itself moved from the `bioinfo repo/` folder to the repository root; `git log --follow` traces a file's history across the move.
