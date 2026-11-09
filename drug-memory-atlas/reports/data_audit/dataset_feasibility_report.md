# Dataset Feasibility Report: Drug Memory Atlas

**Status:** Phase 2 complete (verified against primary sources)
**Date:** 2026-11-03 (revision 2; replaces the snippet-based draft)
**Companion files:** `dataset_manifest.csv`, `geo_sample_tables/` (per-sample GEO metadata, with provenance and SHA-256 checksums)

---

## 0. How this audit was done

- **GEO:** the full SOFT metadata (series and every sample) was downloaded for 8 series with `scripts/audit_geo_metadata.py`. Per-sample tables are in `geo_sample_tables/`.
- **Papers:** methods and data-availability sections were read in the full text of Schaff 2024 (PMC11003565), Schaff 2026 (PMC13261651), Oliveira 2025 (PMC12314525) and Rehman 2021 (PMC8437243).
- **Other repositories:** checked the Zenodo record 11058999 file list, the figshare barcode deposits and the authors' analysis code for Oliveira 2025 (to read the sample-stage labels).
- **References:** all DOIs were checked against Crossref.
- **Downloads:** no expression data were downloaded. Only metadata.

---

## 1. Inclusion criteria (unchanged; fixed before results)

| Tier | Requirement |
|---|---|
| **Tier 1** | Cancer model, documented treatment, **documented drug-free interval**, untreated or pretreatment reference, usable expression data, reconstructable timeline |
| **Tier 2** | Tier 1 + biological replicates + time-matched controls + two or more time points |
| **Tier 3** | Tier 1/2 + lineage barcodes linked to expression, and/or measured same-drug rechallenge |
| **Exploratory** | Missing at least one Tier 1 item; may still qualify for a separate analysis |
| **Excluded** | Cannot address the question |

---

## 2. Verified findings per dataset

### Dataset C: Oliveira et al. 2025, *Cancer Research* (Zenodo 11058999; EGA EGAD50000001495). **Best dataset found.**

- **Model:** colorectal patient-derived organoids. F-016 is MSS and AKT-mutant; CRC0282 is MSI. Both carry expressed CloneTracker XP lineage barcodes, **linked to individual cells**.
- **Experiment 1 (MSS):**
  - First treatment with an AKT inhibitor (MK-2206 or capivasertib), the MEK inhibitor trametinib, or the mTOR inhibitor KU-0063794.
  - Then a **2-week drug holiday**.
  - Then a cross-over to a second drug for 45 days.
  - Then a drug-free expansion of about 2 weeks.
- **Experiment 2 (MSS + MSI):** oxaliplatin or the ERK inhibitor SCH772984, with or without induced chromosomal instability, for 5 weeks, followed by **3 weeks drug-free**.
- **Single-cell sample stages** (from the authors' code): `parental` (DMSO), `under_drug`, and `expansion` (post-holiday), for the first and second treatment windows.
- **Modalities:** scRNA-seq, scMultiome (RNA + ATAC, MSS batch 1), scDNA-seq, bulk, low-pass WGS and barcode tables.
- **Access:**
  - Processed data (Seurat objects, ArchR projects, barcode tables) are **open under CC-BY-4.0**, but as **one 37.4 GB archive**.
  - Raw reads are **EGA controlled-access**. They are not needed.
- **Limitations:**
  - Single-cell libraries pool 3 wells, so there is **likely n = 1 per condition** (to be confirmed from the objects).
  - The post-holiday expansion has no parallel time-matched DMSO arm.
  - Only 2 patients.
  - The second treatment is a *different* drug, so there is **no same-drug rechallenge**.
- **Tier:** **Tier 3 (provisional).** It is eligible for persistence, reversibility, and clonal selection versus within-lineage change. It is *not* eligible for rechallenge.

### GSE145356: Rehman et al. 2021, *Cell*. Colorectal PDX, bulk RNA-seq.

- **Arms** (3 tumours each): vehicle (Saline, DMSO; CTRL n = 4), 5-FU/LV, **CPT-11 DTP** (on treatment, harvested day 28), **CPT-11 regrowth** and **FOLFIRI regrowth** (after treatment stopped; regrowth started 31–44 days after stopping), and CPT-11-resistant (7 months).
- **Data:** HTSeq raw read counts per sample are in GEO (small).
- **Rechallenge:** measured phenotypically. Regrowth tumours were re-implanted, re-treated, and **remained sensitive**. There is no RNA-seq of the rechallenge.
- **Critical caveat:** there are two sequencing batches.
  - Batch A: `CPT_1–3` (DTP) and `CTRL1–4`.
  - Batch B (`66_BRCD_*`): regrowth tumours, Saline, DMSO and 5-FU/LV.
  - Each contrast (DTP vs vehicle; regrowth vs vehicle) is therefore valid **only within its batch**. A direct DTP-vs-regrowth comparison is confounded by batch.
- **Tier:** **Tier 2 (bulk).** It is the **only dataset with true biological replicates** for the persistence contrast, so it is the only one that can reach evidence level E3.

### GSE279162: Schaff et al. 2026, *Cell Genomics*. Melanoma, WM989 A6-G3.

- **Samples:** 9. These are an untreated population (3 sequencing lanes, which are **technical, not biological, replicates**) and one 4-week endpoint per arm:
  - **Continuous arms:** dabrafenib, trametinib, CoCl2, acidic media.
  - **Withdrawal arms:** cisplatin and doxorubicin, given for **2 weeks followed by a 2-week drug holiday**.
- **Barcodes:** gDNA barcodes have 2 biological replicates (figshare). Barcodes from 10x cDNA are on Science Data Bank.
- **Limitations:**
  - There is no on-treatment cisplatin or doxorubicin sample, so only *baseline vs post-withdrawal* is estimable. The treatment-phase effect and the persistence ratio are not.
  - The untreated reference is from day 0, not time-matched.
  - n = 1 single-cell sample per arm.
- **Tier:** **Tier 1** for the cisplatin and doxorubicin arms (exploratory statistics). The other arms are Exploratory.

### GSE253739: Schaff et al. 2024, *Cell Systems*. Melanoma, WM989.

- **Samples:** 12 scRNA-seq samples. Round 1 is dabrafenib + trametinib, cisplatin or CoCl2 (4 weeks). Round 2 crosses each over to all 3 agents, giving 9 combinations.
- **Correction to the earlier draft:** the cisplatin arm **is** a withdrawal design. It is 3 days of 15 µM cisplatin followed by about 25 days drug-free. Cisplatin → cisplatin is therefore a same-drug second exposure after a drug-free period, with a clone-abundance readout.
- **There is no untreated single-cell sample.** The pre-treatment population exists only as gDNA barcode counts.
- **Barcodes:** on figshare (CC-BY-4.0). `FeatureReference_filtered.csv` is 36 MB; the processed starcode outputs are 1.7 GB.
- **Tier:** Exploratory for persistence (no transcriptomic baseline). Strong for **clonal selection and clone-level response to sequential treatment**.

### Checked and not eligible for the persistence analysis

| Accession | Reason |
|---|---|
| GSE150949 (Oren 2021, PC9) | Continuous osimertinib only (days 0/3/7/14). No withdrawal samples in GEO. |
| GSE299589 / GSE299711 (MeRLin) | Continuous in vivo dabrafenib + trametinib until relapse. No withdrawal. |
| GSE142119 (GBM) | No withdrawal documented in the series design. |
| GSE155342 (Chang 2022) | Parental vs DTP bulk only; no withdrawal in GEO. |
| GSE161298 (Rewind) | No withdrawal; same WM989 system. Excluded. |
| Nat Commun 2026 "sequential waves" | A good design (drug release), but no data accession was located. |

---

## 3. Mandatory feasibility gate (revised)

| # | Question | Answer |
|---|---|---|
| 1 | At least 3 suitable studies? | **Yes, narrowly.** Oliveira 2025 (Tier 3), GSE145356 (Tier 2), GSE279162 (Tier 1, two arms). |
| 2 | At least 2 cancer types? | **Yes.** Colorectal (organoid, PDX) and melanoma (cell line). |
| 3 | At least 1 dataset with usable lineage information? | **Yes.** Oliveira 2025 (per-cell), GSE253739 and GSE279162. |
| 4 | Enough withdrawal information? | **Yes** for the 3 studies above. Durations are documented: 2–3 weeks (organoids), about 4–6 weeks (PDX), 2 weeks (WM989). |
| 5 | Independent studies for cross-study validation? | **Partly.** The three studies come from independent labs and models, but use **different drugs**. Only directional and pathway-level comparison is defensible. There is no same-drug, same-model replication. GSE253739 and GSE279162 are **not** independent of each other. |
| 6 | Harmonizable without invalid comparisons? | **Yes, at the effect-size and pathway level only.** No shared expression space; bulk and single-cell kept separate; within-batch contrasts only for GSE145356. |
| 7 | Contribution still distinct? | **Narrowly.** Oliveira 2025 already separates clonal selection from plasticity in its own data. The remaining contribution is a uniform, evidence-graded, replicate-aware re-analysis across independent designs. See the novelty assessment. |

**Gate outcome: PROCEED, with a narrowed scope and the explicit caveats above.**

---

## 4. Revised recommended design

> **Note:** this updates the plan you approved earlier, which was built on the snippet-based draft. That draft centred the work on the melanoma clonal-selection question because no withdrawal data had been verified. The verified data now support a better design, centred on the colorectal organoid study.

**Primary question:**
> For treatment-associated transcriptional programs, how much signal remains after a documented drug-free interval? And, where lineage data exist, is the post-treatment composition shift explained by clonal selection or by within-lineage state change?

| Role | Dataset | Analysis | Maximum evidence level |
|---|---|---|---|
| **Primary** | Oliveira 2025 (CRC organoids) | Parental → under drug → post-holiday: persistence and reversibility per program; clonal-selection vs within-lineage decomposition using per-cell barcodes; scATAC as supporting evidence | E2, with E5-type lineage support (n = 1, so not E3) |
| **Primary (replicated)** | GSE145356 (CRC PDX, bulk) | Within-batch DTP-vs-vehicle and regrowth-vs-vehicle effects with replicate-aware statistics (DESeq2-style) and bootstrap CIs; compare signatures *across* batches only at the gene-set and direction level | E3 |
| **Secondary** | GSE279162 (melanoma) | Baseline vs post-withdrawal for cisplatin and doxorubicin, descriptive; clonal selection from gDNA replicates | E2 (exploratory) |
| **Secondary** | GSE253739 (melanoma) | Clonal selection and within-lineage change across sequential treatment; cisplatin → cisplatin second exposure (clone-level) | lineage evidence only |
| **Cross-study** | All of the above | Directional and pathway agreement of "persistent" programs; explicitly descriptive (n = 3 independent studies, different drugs) | E4 only for programs persistent in two or more *independent* studies |

**Excluded:**
- Rechallenge transcriptomics: no dataset has RNA after a same-drug rechallenge. Rechallenge outcomes are reported only as the published phenotypes (Rehman) or clone abundance (GSE253739).
- Any pooled expression space.
- Any universal or clinical claims.
- Any "epigenetic memory" claim beyond what Oliveira's scATAC directly shows.

---

## 5. Main risks

1. **n = 1 per condition** in all the single-cell data. Persistence calls there are exploratory, and only the bulk PDX data support E3.
2. **Batch confounding** in GSE145356.
3. **The 37.4 GB organoid archive** must be downloaded in full to reach the Seurat objects. That needs disk space and time, and the session's disk allowance may not hold it. Seurat objects (`.rds`) also need R or a conversion step to use in Python.
4. **Different drugs across studies,** so cross-study agreement can only be about shared stress or persistence programs, not drug-specific mechanisms.
5. **Novelty overlap** with Oliveira 2025 and the 2026 cellular-memory review.

---

## 6. Download plan (needs your approval)

| Item | Size | Needed for |
|---|---|---|
| GSE145356 HTSeq counts | under 5 MB | Primary replicated analysis |
| GSE279162 10x matrices | about 100–300 MB (to measure) | Secondary |
| GSE253739 10x matrices | about 200–400 MB (to measure) | Secondary |
| figshare `FeatureReference_filtered.csv` (cell-to-clone) | 36 MB | GSE253739 lineage |
| Science Data Bank barcode output (GSE279162) | unknown | GSE279162 lineage |
| **Zenodo 11058999** | **37.4 GB** | Primary organoid analysis |

**Recommendation:** start with everything except the Zenodo archive (well under 1 GB in total). Build and test the pipeline on GSE145356 first, because it is the only replicated dataset. Handle the 37 GB organoid archive as a separate, deliberate step, after checking disk space or running it on your own machine.
