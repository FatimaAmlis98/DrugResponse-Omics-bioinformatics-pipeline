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
**Phase 5 (primary analyses), in progress.** The user approved the revised design (option A) and the streaming plan on 2026-11-03.

### Infrastructure (done)
- Package `src/drug_memory_atlas/`:
  - config, provenance ledger, verified downloads
  - GEO parsing, metadata schema and condition dictionary
  - QC, depth equalisation
  - DESeq2 wrapper, persistence metrics, lineage decomposition, clone bootstrap
  - BH FDR, replicate bootstrap, E0–E5 rules
  - CLI
- **Tests:** 46 passing; `ruff check .` is clean.
- **Data:**
  - GSE145356, GSE279162, GSE253739
  - Oliveira 2025 organoids, extracted from the 37 GB Zenodo archive by streaming (MD5 verified)
  - Organoid raw counts exported from Seurat with R (`scripts/seurat_export.R`)
- **Docs:** `docs/methodology.md`, `docs/analysis_decisions.md` (D1–D11)

### Results so far (cross-study snapshot)

| Study | Design | Persistence after drug-free interval (projection) | Selection vs within-lineage | Max evidence |
|---|---|---|---|---|
| GSE145356, CRC PDX (bulk, n = 3) | CPT-11 on drug → regrowth | 0.14 (CI 0.01–0.29; robust 0.06–0.18); 179 of 3,889 genes still significant | n/a | E3 (batch caveat) |
| Oliveira, MSS organoid, Exp 1 (2-week holiday) | 4 targeted inhibitors | Trametinib 0.42, MK-2206 0.41, KU 0.15, capivasertib ~0 | Selection ≤ 0.04 despite strong clonal selection (trametinib) | E2 |
| Oliveira, MSI organoid, Exp 2 (3 weeks drug-free) | ERKi, oxaliplatin | ERKi 0.82–0.89; oxaliplatin 0.13 | Uninformative (~10 clones) | E2 |
| Oliveira, MSS organoid, Exp 2 | ERKi, oxaliplatin | ERKi 0.24–0.45; oxaliplatin 0.50–0.94 | Uninformative (3–16 clones) | E2 |
| GSE279162, melanoma (n = 1/arm) | Cisplatin/doxorubicin + 2-week holiday | Shift 7–10 vs noise 2.0 (no on-drug sample) | Selection 0.27 (cisplatin), 0.01 (doxorubicin) | E2 |
| Pathways (Hallmark) | PDX + organoids | **E4:** TNF-α/NF-κB and EMT persistently down in both CRC models (different drugs); up in melanoma | | E4 (2 pathways) |

**Pattern so far (descriptive):**
1. Expression persistence after withdrawal ranges from about 0 to about 0.9. It is **drug- and model-specific**; there is no chemo vs targeted rule (oxaliplatin: 0.13 in MSI, 0.50–0.94 in MSS).
2. Where clone complexity allows the decomposition (melanoma; MSS Exp 1), strong clonal selection coexists with expression shifts that are mostly within-lineage.
3. Only 2 pathways meet E4, both down-regulated in CRC. Melanoma goes the other way.

## Next recommended action
1. **Sensitivity analyses:**
   - organoid responsive-gene threshold
   - leaving out the dominant clone (melanoma, MSS Exp 1)
   - QC and depth parameters
2. **GSE253739:** lineage dynamics under sequential treatment, including the cisplatin → cisplatin second exposure.
3. **Figures** (Part 11): design and evidence landscape, persistence by study, decomposition, pathway E-levels.
4. **Streamlit app** reading only the result files.
5. **Manuscript framework** (Part 14).

## Outstanding issues
- Single-cell datasets have n = 1 per condition, so evidence there is exploratory.
- No time-matched untreated controls in the single-cell data.
- GSE253739: the methods give two trametinib doses (2.5 nM and 2.5 µM).
- Su et al. 2026: no data accession located.
