# Final Report: Drug Memory Atlas

**Date:** 2026-11-08. **Branch:** `quirky-bell-n8w41z`.

This report follows the Phase 9 checklist of the master prompt. **It does not claim the work is publication-ready:** see §5 and §6.

## 1. Implemented functionality

| Component | Where | Notes |
|---|---|---|
| Literature and novelty assessment | `reports/novelty/` | 23 references verified through Crossref; novelty 4/10, recommendation "proceed, narrowed" |
| Dataset feasibility audit | `reports/data_audit/` | GEO SOFT metadata for 8 series, full-text methods, repository listings; inclusion criteria fixed in advance |
| Package `drug_memory_atlas` | `src/` | config; provenance ledger (SHA-256 per output); verified downloads with resume; GEO parsing; metadata schema with explicit condition mapping; QC; depth equalisation; DESeq2 wrapper; persistence/reversibility metrics; shift-share lineage decomposition; clone bootstrap; split-baseline concordance; expression-matched GSEA; E0–E5 evidence rules; CLI |
| Large-archive streaming | `scripts/stream_extract_archive.py` | Extracted 5 GB from a 37 GB Zenodo archive with parallel range requests; whole-archive MD5 verified |
| Analyses | `scripts/run_*.py` | GSE145356 (bulk, replicated), Oliveira 2025 organoids (3 cohorts), GSE279162 and GSE253739 (melanoma, lineage), pathways, sensitivity analyses |
| Workflow | `workflows/Snakefile` | Explicit inputs and outputs per stage; run end to end with Snakemake 9.1.1 (all 49 result tables reproduced) |
| Figures | `reports/figures/` | 5 figures (PNG and PDF); validated colour palette; legends in `figure_legends.md` |
| App | `app/` | Streamlit, 7 pages, reads result files only, states when an analysis is unavailable |
| Manuscript framework | `reports/manuscript/manuscript_draft.md` | Every number cites its source file |
| Documentation | `README.md`, `docs/methodology.md`, `docs/analysis_decisions.md` (D1–D17), `PROJECT_STATUS.md` | |

## 2. Scientific findings (with evidence level)

1. **Public evidence is thin.**
   - Of 10 audited longitudinal datasets, 3 have a verified drug-free interval with an untreated reference.
   - 1 has biological replicates for the persistence contrast.
   - None has RNA after a same-drug rechallenge.
2. **CRC PDX, CPT-11 (E3).**
   - After regrowth, 0.14 of the on-treatment signature remains (95% CI 0.01–0.29). This is robust across checks (0.06–0.18), against a negative control of −0.01.
   - 179 of 3,889 responsive genes remain significantly altered in the same direction.
   - Proliferation programs reverse; TNF-α/NF-κB, hypoxia and apoptosis stay down.
3. **CRC organoids (E2).**
   - After a drug-free interval, persistence ranges from about 0 (capivasertib) to about 0.9 (ERK inhibitor, MSI line). It is drug- **and** line-specific: oxaliplatin is 0.13 in MSI but 0.50–0.94 in MSS.
   - The drug ranking is stable across 9 threshold × depth settings.
4. **Selection vs within-lineage change (exploratory).**
   - In every lineage-traced system, large changes in clonal composition coexist with expression shifts that are mostly within-lineage.
   - Where selection explains a sizeable share, it comes from 1–3 dominant clones; CoCl2 goes from 0.57 to 0.00 without its top clone.
5. **No pathway is reproduced across independent studies (no E4).**
   - Two earlier versions of the analysis suggested otherwise; both were driven by a global, expression-dependent repression of annotated programs in the PDX DTP state (D15, D16).
   - This is reported as a methodological caution.
6. **Clone-level second exposure (GSE253739, exploratory).**
   - After a first cisplatin round, clone fates are concordant across all second drugs: cisplatin → cisplatin selects like switching drugs.
   - After dabrafenib + trametinib, fates under cisplatin are anti-correlated with the others.

## 3. Main figures and tables

**Figures:**
- Fig 1: design landscape
- Fig 2: persistence across studies
- Fig 3: PDX gene-level persistence and robustness
- Fig 4: selection share across lineage systems
- Fig 5: pathway persistence

**Tables:**
- `GSE145356/{persistence_genes,reversibility_summary,sensitivity}.csv`
- `Oliveira2025/**/persistence_by_drug.csv`
- `*/decomposition_summary.csv`
- `pathways/pathway_evidence_levels.csv`
- `GSE253739/clone_fate_concordance.csv`
- `sensitivity_singlecell/*.csv`

## 4. Tests passed

- **60 tests** (`pytest`). They cover:
  - metadata parsing and mapping errors (unmatched, ambiguous, duplicate);
  - validation of missing and negative durations;
  - checksum, resume and corrupt-file handling in downloads;
  - provenance;
  - QC per sample;
  - downsampling;
  - BH correction against statsmodels;
  - replicate bootstrap (it refuses n = 1);
  - persistence ratio edge cases (zero, small, opposite-sign and missing effects);
  - reversibility;
  - decomposition identities (pure selection, pure within-lineage, lost clones);
  - clone assignment;
  - evidence rules (non-independence, direction agreement);
  - GSEA planted-signal and expression-trend checks;
  - split-baseline concordance (removes spurious correlation, keeps real correlation);
  - all 7 app pages.
- **`ruff check .`** is clean.
- **Clean-environment install:** passed (§7).

## 5. Known limitations

- **Small samples:** n = 1 sample per condition in all single-cell data, so no biological replication there.
- **No time-matched controls:** no study kept untreated cells through the drug-free interval, so time in culture is not separated from persistence.
- **PDX batches:** the PDX on-treatment and regrowth contrasts come from different sequencing batches; within-batch contrasts assume an additive batch effect.
- **Different drugs** across studies, so cross-study comparison is descriptive.
- **Low clone complexity** in organoid Experiment 2 makes the decomposition uninformative there.
- **Dominant clones:** selection estimates depend on a few dominant clones.
- **Project-specific evidence scale:** no level implies epigenetic memory or causality.
- **Literature review:** a documented Europe PMC search (199 records, screened by one screener at title/abstract level) replaced the targeted search; full texts of the new studies were not read. Refs 1 and 3 were checked at abstract and table level.

## 6. Remaining work

1. ~~Run the Snakemake workflow end to end~~ Done 2026-11-14: all 20 jobs completed and all 49 result tables reproduced exactly (`reports/reproducibility_check.md`). Not yet repeated on a different machine.
2. ~~Documented literature search~~ Done 2026-11-14 (`reports/novelty/systematic_search/`). It found 17 new relevant studies and lowered the novelty rating to 3.5/10 (see the novelty assessment, revision 3).
3. Read in full the closest studies the search found, and position the work against them before writing the introduction:
   - PanDTP-12 (10.3389/fbinf.2026.1882238)
   - TraCSED (10.1038/s41540-024-00485-8)
   - the barcode phenotype-dynamics framework (10.1038/s41467-025-59479-7)
   - the untreated-control preprint (10.21203/rs.3.rs-11337829/v1)
   - the 2026 reviews (Shi et al.; Mfonfu et al.)
4. Check whether the gastro-oesophageal organoid data (10.1101/2025.07.29.667467) are public. That preprint independently reports NF-κB staying down after chemotherapy, matching the PDX E3 result.
5. Optionally re-analyse the gDNA barcode counts (figshare) for GSE253739 and GSE279162, which give replicate-level clone abundance, to strengthen the selection analyses.

## 7. Clean-environment check

Passed on 2026-11-08:
1. Fresh Python 3.13 virtual environment.
2. `pip install -e ".[analysis,app,dev]"` completed with no dependency errors.
3. All 60 tests passed in that environment, and `ruff check .` was clean.

R and SeuratObject are system dependencies (installed via apt) and are needed only to export the organoid Seurat objects.

## 8. Recommended next research steps

- **Better designs, not more re-analysis.** The questions here need designs with a **time-matched untreated arm through the drug-free interval** and **biological replicates** at single-cell resolution, and ideally **RNA after same-drug rechallenge**. No public dataset found has all three; a small, purpose-built experiment would be more informative than further re-analysis.
- **Within-lineage test with replicates.** Test the within-lineage state change with the authors' replicate gDNA barcode data.
- **Search for further datasets.** In particular, find the data for Su et al. 2026 (drug-release time course), which could add an independent melanoma persistence series.
