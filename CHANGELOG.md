# Changelog

All notable changes are recorded here. The format follows Keep a Changelog; versions follow SemVer.

## [Unreleased]

### Added
- Phase 0: project skeleton, Python 3.11 environment, configuration files, licensing and citation metadata.
- Phase 1: literature review (`docs/literature_review.md`), comparison table
  (`results/tables/literature_comparison.csv`), research-gap assessment and research protocol.
- Phase 2: acquisition (with MD5/SHA256 integrity), manifest, tiered cell-line harmonization, CMP RNA-seq extraction and feasibility audit; audit PASSED on real GDSC2, CMP, CTRP and GEO data.
- Phase 3: preprocessing (gene annotation and filters, TPM-scale detection, GDSC2 responses, CTRP AUC on full and GDSC2-shared dose ranges, GPL96 probe map), sample/response QC, distribution figures and report.
- Phase 4: subtype annotation (Dai 2017 + derived fill-in), Spearman/partial/DE discovery for paclitaxel and epirubicin, locked 50-gene signatures (SHA256), volcano/heatmap/scatter figures, discovery report.
- Phase 5: MSigDB 2026.2 (Hallmark, Reactome, GO:BP) prerank GSEA with primary, all-expressed and TN-adjusted rankings; rank-based single-sample pathway scores; dot plots, comparison figure and report.
- Phase 6: CTRP cross-screen replication at gene, pathway (single-sample), signature and GSEA levels; all/shared/CTRP-only line sets; replication figures and report.
- Phase 7: H1 test (bootstrap + size-matched random-set null), stability scores with permutation-calibrated null, leave-one-out, metric/method/filter/subtype robustness; figures and report. H1 not supported.
- Phase 8: lock-verified transport of signatures to GSE25065/GSE20271; AUROC/AUPRC, ER-adjusted logistic models, arm interaction, proliferation and ridge comparators; figure and report.
- Phases 9–10: Snakemake workflow, `report` command (pipeline_summary.md from tables), GitHub Actions CI, Snakemake dry-run test; full re-run reproduced all results.
- Phase 11: README (results, architecture, limitations, CI badge), CONTRIBUTING, installation, tutorial, methodology, reproducibility and updated data-sources documentation.
- Phase 12: manuscript draft (abstract, introduction, methods, results, discussion, limitations; assembled main_manuscript.md), references.bib generated from the literature table with verification flags, journal assessment and pre-submission checklist. Not submitted.

### Fixed
- Snakefile called the console script (failed without an activated venv); now uses the running interpreter.
- Signature lock timestamp was rewritten on re-run; lock is now immutable.
- Stability-score null corrected (≈0.38, not 0.25) after synthetic validation, before real-data use.
- Downloader compared decompressed bytes with gzip Content-Length; now compares wire bytes.
- CMP `rsem_tpm` is already log2(TPM+1); the first preprocessing run double-logged it. Scale is now detected and verified (TPM sum ~1e6).

### Changed
- Doxorubicin replaced by epirubicin (no GDSC2 records); AUC co-primary; expression from Cell Model Passports; CTRP from Zenodo raw replicates (all approved 2026-11-03).
