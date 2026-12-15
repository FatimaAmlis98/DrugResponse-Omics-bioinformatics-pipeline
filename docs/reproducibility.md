# Reproducibility

## What is fixed
- **Software:** exact package versions in `requirements-lock.txt` (Python 3.11.18). The package version is in `pyproject.toml` and is stamped on every figure.
- **Data:** releases and URLs in `config/datasets.yaml`; SHA256 for every file in `data/manifest.csv`. Analyses refuse unregistered or modified files.
- **Randomness:** one project seed (`20261103`, `config/project.yaml`) drives GSEA permutations, bootstraps, random-set nulls, permutation nulls and the ridge CV folds.
- **Analysis plan:** `docs/final_research_protocol.md`, with a dated amendment log. Each amendment was committed **before** the analysis it governs. Commit order on `main` (each rule commit is an ancestor of its results commit):
  - `ff66f08` discovery rules → Phase 4 results `87a64ba`
  - `c8fb8e6` pathway rules → `09f476d`
  - `f3fe817` replication metrics → `4857cc3`
  - `9f6ae2f` H1/robustness → `c0574ea`
  - `b854a0c` clinical plan → `eb92cb3`
  - These IDs are from the repository history as rewritten on 15 December 2026, which, like the earlier rewrite on 30 November, changed commit IDs but not these commits’ changes or timestamps. Earlier copies of this file cited the original and 30 November IDs: `c0e17d1`→`ff66f08`→`ff66f08`, `1b0e3a5`→`87a64ba`→`87a64ba`, `ad27edb`→`c8fb8e6`→`c8fb8e6`, `090c4dc`→`09f476d`→`09f476d`, `64cfc43`→`f3fe817`→`f3fe817`, `c87a4ec`→`4857cc3`→`4857cc3`, `4cfa811`→`9f6ae2f`→`9f6ae2f`, `9f2033d`→`c0574ea`→`c0574ea`, `598e7d5`→`b854a0c`→`b854a0c`, `9d1d97f`→`eb92cb3`→`eb92cb3`.
- **Signatures:** locked with SHA256 `080e5a7eefffa003727c88d2e50575f341ba21f221b290340c419a17c6a5b9de` before any replication or clinical analysis.

## Verified
A complete Snakemake re-run from the audit stage reproduced:
- the signature lock;
- the H1 test table exactly;
- the clinical results to 2e-16;
- all other tables to ≤ 1e-8.

Details: `docs/phase_09_10_workflow_testing_report.md`.

On 2026-12-15 the whole workflow was run again from a fresh clone (`snakemake --forceall`, all ~2 GB of inputs re-downloaded; 10 of 10 steps, 19 min on 4 cores). All 43 result tables matched the committed versions to ≤ 1.4e-8 and the signature SHA256 was unchanged. Only timestamps differed: `--forceall` deletes outputs first, so `signature_lock.json` and `pipeline_summary.md` record the new run time.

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
