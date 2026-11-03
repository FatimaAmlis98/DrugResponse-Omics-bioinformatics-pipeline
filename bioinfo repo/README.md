# DrugResponse-Omics

An open, provenance-tracked Python workflow for breast cancer drug-response association analysis. It covers cross-screen replication (GDSC2 → CTRP v2) and fixed-signature transport to neoadjuvant clinical cohorts (GEO).

> **Project status (2026-11-03): analysis phases 0–8 complete. H1 (pathways more reproducible than genes) NOT supported; clinical associations largely explained by ER status. Next: workflow automation, tests, documentation, manuscript.**
> No association analysis has been run yet. See [`results/reports/data_feasibility_report.md`](results/reports/data_feasibility_report.md).

## Research focus (approved 2026-11-03)
The literature review ([`docs/literature_review.md`](docs/literature_review.md)) found that gene-level drug-response biomarker discovery and replication in breast cancer cell lines has already been done (e.g. Safikhani 2017). The proposed contribution is therefore a **pre-registered comparison of gene-level vs pathway-level reproducibility** with explicit handling of shared cell lines, plus a regimen-aware clinical transport analysis. See [`docs/research_gap_assessment.md`](docs/research_gap_assessment.md) and [`docs/final_research_protocol.md`](docs/final_research_protocol.md).

## Data sources

| Role | Resource |
|---|---|
| Discovery response | GDSC2 release 8.5 |
| Expression | Cell Model Passports RNA-seq `rnaseq_all_20250117` |
| Replication response | CTRP v2 raw replicates (Zenodo 10.5281/zenodo.17981848) |
| Clinical cohorts | GSE25065, GSE20271 (Affymetrix HG-U133A) |

Raw data are **not** redistributed; see [`data/README.md`](data/README.md) for licences.

## Install
```bash
cd "bioinfo repo"
python3.11 -m venv .venv
.venv/bin/pip install -e ".[dev]"
```

## Use
```bash
.venv/bin/drugresponse-omics acquire          # download + register in data/manifest.csv
.venv/bin/drugresponse-omics acquire --allow-large
.venv/bin/drugresponse-omics manifest
.venv/bin/drugresponse-omics audit            # Phase 2 tables -> results/tables/
.venv/bin/drugresponse-omics preprocess       # Phase 3 inputs + QC -> data/processed/, results/
.venv/bin/drugresponse-omics discover         # Phase 4 associations + locked signatures
.venv/bin/drugresponse-omics pathways         # Phase 5 GSEA prerank + single-sample pathway scores
.venv/bin/drugresponse-omics validate         # Phase 6 CTRP cross-screen replication
.venv/bin/drugresponse-omics robustness       # Phase 7 robustness, stability, H1 test
.venv/bin/drugresponse-omics clinical         # Phase 8 locked-signature transport to GEO cohorts
.venv/bin/drugresponse-omics report           # results/reports/pipeline_summary.md from tables
snakemake -s workflows/Snakefile --cores 4 --configfile config/project.yaml   # everything
.venv/bin/pytest -q                           # tests (synthetic data only)
```

## Layout
```
config/      project, drug and dataset configuration
data/        raw/processed/external (git-ignored) + manifest
src/drugresponse_omics/   package (acquisition, data_manifest, harmonization, audit, cli)
tests/       unit + synthetic end-to-end tests
docs/        reports, literature review, protocol
results/     tables, figures, reports
scripts/     one-off build scripts (e.g. literature table)
manuscript/  written only from completed analyses
```

## Principles
- No number appears in a report unless the code computed it from a file listed in the manifest.
- Validation data are never read by discovery steps.
- Cross-screen replication on shared cell lines is not described as independent validation.
- Cell-line findings are not described as clinically validated.

## Licence
MIT for the code; third-party data keep their own terms. See `CITATION.cff` for how to cite.
