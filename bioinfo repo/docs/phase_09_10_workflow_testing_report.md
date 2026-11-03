# Phases 9–10: reusable workflow, testing and software quality

**Date:** 2026-11-03. **Status: PASSED, with the limitations listed in §4.**

## Phase 9: workflow
- **`workflows/Snakefile`** chains the stages acquire → audit → preprocess → discover → pathways → validate → robustness → clinical → report. Each stage is one CLI command, and outputs are the stages' key tables. Run it from the project root:
  ```bash
  snakemake -s workflows/Snakefile --cores 4 --configfile config/project.yaml
  ```
  Downloads above 1 GB need `--config allow_large=True`.
- Rules call the CLI through the interpreter running Snakemake (`sys.executable -m drugresponse_omics.cli`). The first version called the console script, which failed when the virtual environment was not activated. That was found and fixed during this phase.
- **CLI:**
  ```
  drugresponse-omics {acquire,manifest,audit,preprocess,discover,pathways,validate,robustness,clinical,report}
  ```
- **`drugresponse-omics report`** writes `results/reports/pipeline_summary.md`. Every number in it is read from `results/tables/` at generation time.
- **Configuration:** cancer type filters, drugs (GDSC2 IDs, CTRP compounds, relation labels), datasets (URLs, releases, licences, checksums), expression-source priority and feasibility targets live in `config/*.yaml`.

### Reproducibility check (executed)
- The entire pipeline was re-run from the audit stage with `snakemake --forcerun audit` (9 jobs, 5.5 min on 4 CPUs). The results were then compared with the outputs from the step-by-step development runs:

| Output | Result |
|---|---|
| Signature lock SHA256 | identical (`080e5a7e…`) |
| `h1_gene_vs_pathway_test.csv` | identical (max abs difference 0) |
| `biomarker_summary.csv` | identical (0) |
| `clinical_validation.csv` | max abs difference 2.2e-16 |
| Other tables | max abs difference ≤ 1e-8 (floating point) |

- **Fix found by this check:** re-running `discover` rewrote the lock timestamp. The lock is now immutable:
  - an unchanged digest keeps the original `locked_utc`;
  - a changed digest raises an error and leaves both lock files untouched.
  - Tested in `tests/test_discovery.py::test_signature_lock_is_immutable`.

## Phase 10: tests and quality
- **`pytest -v`: 49 tests pass** (4 warnings from GSEApy about tied ranks, explained in the pathway report). All test data are **synthetic** and labelled as such. Tests cover:
  - downloads (retry, completeness incl. gzip encoding, proxy 403, MD5, size approval);
  - the manifest and checksum guard;
  - identifier mapping (priority, tiers, matched-normal collision);
  - drug matching;
  - TPM-scale detection (no double-log);
  - gene filtering;
  - AUC computation;
  - QC flags;
  - statistics against scipy and statsmodels;
  - partial correlation, DE grouping, planted-signal discovery and the signature rule/lock;
  - GSEA prerank and single-sample scores;
  - replication metrics;
  - the stability score with its permutation null;
  - the H1 bootstrap;
  - clinical lock verification, probe collapse and AUROC orientation;
  - a **synthetic end-to-end audit**;
  - a **Snakemake dry run** on a fresh project.
- **Static checks:** `ruff check src tests scripts` passes (pyflakes, pycodestyle, isort, bugbear, pyupgrade rules).
- **Dependency check:** `pip check` reports no broken requirements. Exact versions are in `requirements-lock.txt`.
- **CI:** `.github/workflows/tests.yml` (at the repository root, working directory `bioinfo repo/`) runs lint, tests and `pip check` on Python 3.11 for every push and pull request.

## 4. Limitations (honest status)
1. **No fully synthetic end-to-end run of every stage.** The audit stage has a synthetic end-to-end test, and every later stage has unit tests of its components. Stages 3–8 run end to end only on the real data (above), because a realistic synthetic dataset would need synthetic RNA-seq archives, GMT files and GEO matrices. The Snakemake DAG is tested by dry run.
2. **Breast-specific elements.** The workflow is configuration-driven, but two parts are specific to breast cancer:
   - subtype annotation (Dai 2017 table, ER/HER2/TN grouping, marker-gene classifier);
   - the clinical-cohort column mappings (GEO characteristic names).
   
   Reusing it for another cancer needs a new subtype source and cohort mapping. The pipeline is therefore *reusable with adaptation*, not plug-and-play for any cancer type.
3. **CI has not run on real data** (by design: restricted datasets are never downloaded in CI).
4. **"Production-ready" is not claimed.** This is research software at version 0.1.0.dev0.
