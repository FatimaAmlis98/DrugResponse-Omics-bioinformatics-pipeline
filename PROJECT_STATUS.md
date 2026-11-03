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
**Phases 3–4 in progress.** The user approved the revised design (option A) and the streaming plan on 2026-11-03.

### Done in this phase
- Package `src/drug_memory_atlas/`:
  - configuration
  - provenance ledger (`data/processed/provenance.jsonl`)
  - download manager (resume, size and checksum checks)
  - GEO parsing
  - metadata schema and condition mapping (`config/datasets.yaml`)
  - Benjamini-Hochberg FDR by family
  - replicate-level bootstrap
  - persistence and reversibility metrics
  - E0–E5 evidence rules
  - DESeq2 wrapper
  - CLI (`audit`, `download`, `harmonize`)
- **Tests:** 37 passing (`pytest`); `ruff check .` is clean.
- **Downloaded:**
  - GSE145356 counts (5.7 MB)
  - GSE279162 matrices (728 MB)
  - GSE253739 matrices (614 MB)
  - figshare cell-to-clone table (35 MB)
  - Oliveira barcode tables (streamed)
- **Running:** streaming extraction of the Oliveira Seurat objects from the 37 GB Zenodo archive (`scripts/stream_extract_archive.py`; log in `data/raw/oliveira2025/extraction.log`).
- **First result:** GSE145356 persistence analysis (`reports/statistical_results/GSE145356/`). The CPT-11 DTP state is largely reversed after regrowth (projection 0.14, 95% CI 0.01–0.29). 179 of 3,889 responsive genes remain significantly altered in the same direction.

## Next recommended action
1. When the extraction finishes: check the MD5 result, then read the Seurat objects (R is not installed; try the Python `rdata` package, otherwise install R).
2. Sensitivity analyses for GSE145356.
3. Quality control and pseudobulk for GSE279162; lineage tables for GSE253739.
4. Write `docs/methodology.md` and `docs/analysis_decisions.md`.

## Outstanding issues
- GSE253739: the methods give two different trametinib doses (2.5 nM and 2.5 µM).
- Oliveira: replicate structure still to be confirmed.
- Su et al. 2026: no data accession located.
