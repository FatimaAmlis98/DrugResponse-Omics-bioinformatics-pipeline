# Reproducibility

## What is fixed
- **Software:** exact package versions in `requirements-lock.txt` (Python 3.11.18). The package version is in `pyproject.toml` and is stamped on every figure.
- **Data:** releases and URLs in `config/datasets.yaml`; SHA256 for every file in `data/manifest.csv`. Analyses refuse unregistered or modified files.
- **Randomness:** one project seed (`20261103`, `config/project.yaml`) drives GSEA permutations, bootstraps, random-set nulls, permutation nulls and the ridge CV folds.
- **Analysis plan:** `docs/final_research_protocol.md`, with a dated amendment log. Each amendment was committed **before** the analysis it governs. Commit order on `main` (each rule commit is an ancestor of its results commit):
  - `dab0620` discovery rules → Phase 4 results `ddf9aa6`
  - `98c3462` pathway rules → `d90cb7f`
  - `d9ba73f` replication metrics → `58ee91d`
  - `b5dd49b` H1/robustness → `9dc872d`
  - `a48d5dc` clinical plan → `8e4afae`
  - These IDs are from the repository history as rewritten on 30 November 2026, which changed commit authorship but not these commits’ changes or timestamps. Earlier copies of this file cited the pre-rewrite IDs: `c0e17d1`→`dab0620`, `1b0e3a5`→`ddf9aa6`, `ad27edb`→`98c3462`, `090c4dc`→`d90cb7f`, `64cfc43`→`d9ba73f`, `c87a4ec`→`58ee91d`, `4cfa811`→`b5dd49b`, `598e7d5`→`a48d5dc`, `9d1d97f`→`8e4afae`, `9f2033d`→`9dc872d`.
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
