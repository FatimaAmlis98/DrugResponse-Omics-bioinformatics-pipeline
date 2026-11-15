# Reproducibility

## What is fixed
- **Software:** exact package versions in `requirements-lock.txt` (Python 3.11.18). The package version is in `pyproject.toml` and is stamped on every figure.
- **Data:** releases and URLs in `config/datasets.yaml`; SHA256 for every file in `data/manifest.csv`. Analyses refuse unregistered or modified files.
- **Randomness:** one project seed (`20261103`, `config/project.yaml`) drives GSEA permutations, bootstraps, random-set nulls, permutation nulls and the ridge CV folds.
- **Analysis plan:** `docs/final_research_protocol.md`, with a dated amendment log. Each amendment was committed **before** the analysis it governs. Commit order on branch `great-pascal-tz115c`:
  - `c0e17d1` discovery rules → Phase 4 results `1b0e3a5`
  - `ad27edb` pathway rules → `090c4dc`
  - `64cfc43` replication metrics → `c87a4ec`
  - `4cfa811` H1/robustness → `9f2033d`
  - `598e7d5` clinical plan → `9d1d97f`
- **Signatures:** locked with SHA256 `080e5a7eefffa003727c88d2e50575f341ba21f221b290340c419a17c6a5b9de` before any replication or clinical analysis.

## Verified
A complete Snakemake re-run from the audit stage reproduced:
- the signature lock;
- the H1 test table exactly;
- the clinical results to 2e-16;
- all other tables to ≤ 1e-8.

Details: `docs/phase_09_10_workflow_testing_report.md`.

## To reproduce
```bash
git clone https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline.git
cd DrugResponse-Omics-bioinformatics-pipeline
python3.11 -m venv .venv
.venv/bin/pip install -r requirements-lock.txt && .venv/bin/pip install -e . --no-deps
.venv/bin/drugresponse-omics acquire --allow-large
.venv/bin/snakemake -s workflows/Snakefile --cores 4 --configfile config/project.yaml
```
Then compare `results/tables/` with the committed versions. Files labelled "latest" (Cell Model Passports model list and gene identifiers) may change upstream. The manifest checksums show whether your copy matches the one analysed.

## Known sources of non-determinism
- GSEApy breaks tied ranks arbitrarily. With a fixed seed and inputs it was deterministic here; it may differ across GSEApy versions.
- Matplotlib PDF files embed creation timestamps, so PDFs differ byte-for-byte between runs while their content is identical.
