# Project Status

**Last updated:** 2026-11-03

## Completed
- **Phase 0:** inspected the repository. It started empty (branch `quirky-bell-n8w41z`). Python 3.13 is available; analysis packages are not installed yet.
- **Phase 1:** novelty assessment and literature matrix (23 entries). All four starting references are verified through Crossref; Refs 1 and 3 were checked at abstract and table level.
- **Phase 2:** dataset feasibility audit, verified against the GEO sample metadata, the full-text methods of 4 papers, Zenodo, figshare and the authors' code.

## Key results of the audit
- **3 datasets have a verified drug-free interval:**
  - Oliveira 2025, colorectal organoids, Zenodo 11058999 (Tier 3)
  - GSE145356, colorectal PDX, bulk (Tier 2; the only one with replicates)
  - GSE279162, melanoma (Tier 1, cisplatin and doxorubicin arms)
- GSE253739 is mainly useful for clonal selection (no untreated single-cell sample; the cisplatin arm includes a drug-free period).
- 6 other well-known datasets have no withdrawal arm.
- Feasibility gate: **proceed, narrowed** (feasibility report §3–4). Novelty is 4/10.

## Current phase
**Waiting for user approval** of:
1. the *revised* design (feasibility report §4), which now centres on the colorectal organoid and PDX data rather than the melanoma-only plan approved earlier;
2. the download plan (feasibility report §6): the small GEO and figshare files (under 1 GB) now, and the 37.4 GB Zenodo archive as a separate decision.

## Files
- `reports/novelty/novelty_assessment.md`, `reports/novelty/literature_matrix.csv`
- `reports/data_audit/dataset_feasibility_report.md`, `reports/data_audit/dataset_manifest.csv`
- `reports/data_audit/geo_sample_tables/`: per-sample GEO metadata for 8 series, with `provenance.json` (URL, UTC time, SHA-256)
- `scripts/audit_geo_metadata.py`: rebuilds those tables (standard library only)
- `README.md`, `.gitignore`

## Tests run
None yet. The audit script was run successfully on 8 accessions; unit tests come in Phase 3.

## Outstanding issues
- The methods text gives two different trametinib doses for GSE253739 (2.5 nM and 2.5 µM); this needs checking.
- The replicate structure inside the Oliveira Seurat objects is still to be confirmed (likely n = 1 per stage).
- No data accession was found for Su et al. 2026 (Nat Commun, drug-release time course).

## Next recommended action
After approval:
1. **Phase 3:** package skeleton, config, provenance, metadata schema and tests.
2. **Phase 4:** download the small datasets.
3. Build the replicate-aware persistence analysis on GSE145356 first.
