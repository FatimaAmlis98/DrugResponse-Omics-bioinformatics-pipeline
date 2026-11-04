# Tutorial: running the analysis

All commands run from the project root (`bioinfo repo/`) after installation.

## 1. Download data and record provenance
```bash
.venv/bin/drugresponse-omics acquire                  # files below the 1 GB threshold
.venv/bin/drugresponse-omics acquire --allow-large    # includes the 1.1 GB CMP RNA-seq archive
.venv/bin/drugresponse-omics manifest                 # what was downloaded, with SHA256
```
Failed or blocked downloads are logged in `results/reports/acquisition_attempts.csv`. Later stages refuse to use any file that is not in `data/manifest.csv`, or whose checksum has changed.

## 2. Run the stages
| Command | Phase | Main outputs |
|---|---|---|
| `audit` | 2 | `drug_coverage.csv`, `cell_line_overlap.csv`, `cell_line_mapping.csv`, `clinical_cohort_summary.csv` |
| `preprocess` | 3 | `data/processed/*`, `preprocessing_summary.csv`, QC tables, distribution figures |
| `discover` | 4 | `{drug}_biomarkers.csv`, `biomarker_summary.csv`, `locked_signatures.csv` + `signature_lock.json` |
| `pathways` | 5 | `{drug}_pathways.csv`, `pathway_single_sample_associations.csv`, dot plots |
| `validate` | 6 | `ctrp_validation.csv`, `biomarker_replication.csv`, `pathway_replication.csv`, `signature_replication.csv` |
| `robustness` | 7 | `h1_gene_vs_pathway_test.csv`, `robustness_summary.csv`, `biomarker_stability.csv` |
| `clinical` | 8 | `clinical_validation.csv`, clinical figure |
| `report` | — | `results/reports/pipeline_summary.md` |

Or run everything:
```bash
.venv/bin/snakemake -s workflows/Snakefile --cores 4 --configfile config/project.yaml
```

## 3. The signature lock
`discover` writes the signatures and a SHA256 digest. `validate` and `clinical` use them unchanged, and `clinical` verifies the digest before reading any patient expression data. Re-running `discover` on the same data keeps the lock. If the signatures change, it stops with an error rather than silently re-locking. Re-locking is a deliberate act: delete `signature_lock.json` and record a protocol amendment.

## 4. Adapting to another study
Edit `config/drugs.yaml`. For each drug, give the GDSC2 `DRUG_ID`s, the CTRP compound names and a `ctrp_relation` label.

To change the cancer type, edit `cancer_filters` in `config/project.yaml`. Note that subtype annotation (`annotations.py`) and the clinical-cohort column mappings (`clinical_validation.py`) are breast-specific and must be adapted for other cancers; see `docs/phase_09_10_workflow_testing_report.md` §4.
