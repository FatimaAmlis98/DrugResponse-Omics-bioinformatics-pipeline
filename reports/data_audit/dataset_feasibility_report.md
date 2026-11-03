# Dataset Feasibility Report: Drug Memory Atlas

**Status:** PRELIMINARY, Phase 2 (Part 3 of the master prompt)
**Date:** 2026-11-03
**Companion file:** `dataset_manifest.csv`

---

## 0. Critical limitation of this audit

The master prompt requires inspecting **actual GEO sample lists, characteristics and supplementary files**. That was **not possible**: this session's network policy blocks `www.ncbi.nlm.nih.gov`, `zenodo.org`, `www.ebi.ac.uk`, `doi.org` and the metadata mirrors. Every entry below comes from web-search snippets of paper abstracts and data-availability statements.

As a result:

- **No dataset could be verified** for a drug-free (withdrawal) interval, time-matched controls, replicate counts, cell counts or barcode-to-cell linkage.
- Unverifiable fields are recorded as `unknown`. Nothing has been inferred from titles.
- **No tier assignment below is final.**

To finish this audit, allow these hosts in the environment's network settings: `ncbi.nlm.nih.gov` (including `ftp.` and `eutils.`), `ebi.ac.uk`, `zenodo.org`, `doi.org`.

---

## 1. Inclusion criteria (fixed before looking at results)

**Primary persistence analysis (Tier 1), all required:**
- an identifiable cancer model
- a documented treatment (agent, dose, duration)
- a **documented drug-free interval** after treatment
- an untreated or pretreatment reference
- usable expression data (counts preferred)
- enough metadata to rebuild the timeline

**Tier 2:** Tier 1, plus biological replicates, time-matched untreated controls and two or more time points.

**Tier 3:** Tier 1 or 2, plus barcodes linked to single-cell expression, and/or a measured same-drug rechallenge after withdrawal.

**Exploratory:** relevant, but missing at least one Tier 1 item. It may still qualify for a *separate* analysis (for example, clonal selection without withdrawal).

**Excluded:** cannot answer the question, or its contents cannot be confirmed.

---

## 2. The three named candidate datasets

### Dataset A: GSE253739 (Schaff et al., Cell Systems 2024)

| Question | Answer from available evidence |
|---|---|
| Samples and conditions | WM989 melanoma. A first treatment with dabrafenib + trametinib, then a second treatment with dabrafenib + trametinib, cisplatin or CoCl2. The paper's UMAP shows 9 first/second-treatment combinations. **Exact GSM list not inspected.** |
| Matched controls | unknown |
| Withdrawal or drug holiday | **Not documented** in any retrieved text. "Sequential" means switching treatments; that is not a drug-free interval. |
| Multiple time points | Yes, reported: about 4 weeks and 6.5–8 weeks |
| Barcodes in deposited files | Barcoding is reported; whether barcode-to-cell tables are in GEO is **unknown** |
| Barcode linked to expression per cell | Implied by the paper's clone-level expression analysis; **unverified** |
| Rechallenge measured | A second treatment, yes. A same-drug rechallenge **after washout** is not verified. |
| Biological replicates | unknown |
| Cells per condition | unknown |
| Files | Raw data about 613 MB (snippet); BioProject PRJNA1065896 |

**Provisional tier:** Exploratory for persistence. A **strong candidate (Tier 3-like) for clonal selection versus within-lineage state**, which does not require a withdrawal.

### Dataset B: GSE279162 (Schaff et al., Cell Genomics 2026)

| Question | Answer |
|---|---|
| Treatments | Acid, cisplatin, CoCl2, dabrafenib, doxorubicin, trametinib (six conditions) |
| Withdrawal interval | unknown |
| Rechallenge | unknown |
| Untreated controls | unknown (a pre-treatment barcoded population is implied by "pre-existing states") |
| Barcodes usable | Barcodes are reported; usability is unverified |
| Replicates | unknown |
| Longitudinal or endpoint | It appears to be **endpoint conditions** after splitting one barcoded population; unverified |
| Can it validate A independently? | **No.** It comes from the same lab family and the same WM989 lineage (A6-G3 subline). It can test *robustness*, not *independent replication*. |

**Provisional tier:** Exploratory.

### Dataset C: Zenodo 11058999 / DOI 10.1158/0008-5472.CAN-25-0999

- The DOI **could not be found** in searches. The prefix belongs to *Cancer Research*, but no matching article surfaced.
- The Zenodo record was not reachable, and search returned no description of it.
- It is **not confirmed** that this record belongs to this paper, or that it contains expression data.

**Provisional tier:** **Excluded until verified.** Please check this DOI. It may contain a typo.

---

## 3. Additional candidates found

These are listed in `dataset_manifest.csv`. All are **Exploratory pending verification**.

| Accession | Cancer | Why it matters | Key unknown |
|---|---|---|---|
| GSE150949 (Oren 2021, Watermelon) | NSCLC, PC9 | Expressed lineage barcodes; resensitization after drug removal reported | Were post-withdrawal cells sequenced? |
| GSE145356 (Rehman 2021) | Colorectal (PDX) | A reversible DTP state with recurrence after stopping treatment | Bulk only; sample design unknown |
| GSE155227 (Chang 2022) | Breast HER2+ | scRNA-seq + barcodes, a second cancer type | Withdrawal arm |
| GSE142119 | Glioblastoma | Separates genetic and non-genetic resistance | Withdrawal arm |
| GSE299589 / GSE299711 (MeRLin) | Melanoma | Newer barcoding + scRNA-seq | Withdrawal arm; independence from WM989 |
| Marsolier 2022 (TNBC) | Breast TNBC | Single-cell chromatin + lineage: rare epigenetic evidence | scRNA accession |
| Nat Commun 2026 "sequential waves" | Melanoma | An explicit **drug-release** time course (hysteresis) | Data accession |
| CCD-organoid regrowth (PMC12179298) | Colorectal | Time-course scRNA-seq of **regrowth after chemotherapy** | Accession, year |
| GSE161298 (Rewind) | Melanoma, WM989 | Pre-existing state | Same system as A and B |

---

## 4. Mandatory feasibility gate

| # | Question | Current answer |
|---|---|---|
| 1 | At least 3 suitable (Tier 1) studies? | **Unknown, currently 0 verified.** At least 4 promising candidates (GSE150949, GSE145356, the Nat Commun 2026 release study, CCD-organoid) need checking. |
| 2 | At least 2 cancer types? | Among candidates, yes (melanoma, NSCLC, colorectal, breast). Among verified datasets, **none**. |
| 3 | At least 1 dataset with usable lineage information? | **Probably yes** (GSE253739, GSE279162, GSE150949), pending a file check. |
| 4 | Enough withdrawal information? | **Not established.** This is the main risk. |
| 5 | Independent studies for cross-study validation? | **Not yet.** A and B are **not independent**. Independence requires a non-WM989 dataset, such as PC9 or colorectal. |
| 6 | Can studies be harmonized without invalid comparisons? | Only at the signature, pathway or effect-size level, and only within matching designs. Pooling expression spaces would not be valid. |
| 7 | Is the contribution still distinct from the literature? | Narrowly, yes: as an evidence-graded *method* (see the novelty assessment, rating 4/10). |

**Gate outcome:** several answers are "no" or "unknown". Under the prompt's own rules, the project **must be narrowed**, and it **cannot proceed to large downloads** until GEO access confirms the designs.

---

## 5. Recommended research design

**Primary question (narrowed):**
> In barcoded single-cell melanoma data, how much of the post-treatment change in cell-state composition comes from clonal selection versus within-lineage state change? And which treatment-associated programs remain after a documented drug-free interval, where such an interval exists?

**Primary analysis.** Clonal selection versus within-lineage state decomposition on GSE253739. This needs only barcodes and treatment conditions, not withdrawal. Use GSE279162 as a *same-system robustness check*, explicitly **not** as independent replication.

**Secondary analysis.** Persistence and reversibility (with persistence ratios, replicate-level bootstrap and the E0–E5 scale), applied **only** to datasets whose drug-free interval is verified in GEO. The first candidates to check are GSE150949, GSE145356, the Nat Commun 2026 release study and the CCD-organoid regrowth study.

**Exclude for now:**
- Rechallenge analysis: no verified same-drug rechallenge after washout.
- Dataset C: unverified.
- Any multi-cancer "memory" conclusion.
- Any claim of epigenetic memory, except possibly from Marsolier 2022 if its single-cell data are available.

## 6. Main risks

1. **No public single-cell dataset has a verified drug-free interval with time-matched controls.** If confirmed, the persistence arm collapses and only the clonal-selection arm remains.
2. **Non-independence:** most barcoded melanoma data come from one lineage of WM989 studies.
3. **Barcode files may not be deposited,** or may not be linked per cell.
4. **Lack of replicates:** many cell-line scRNA-seq experiments have n = 1 per condition. Their differential expression results would be exploratory only.
5. **Novelty overlap** with the 2026 cellular-memory review (Ref. 1).

## 7. Next steps that need your input

1. **Allow the network hosts** listed in §0 so GEO sample tables and file lists can be checked. This takes about 1 hour of work and downloads only small metadata files.
2. **Check the Dataset C DOI.**
3. **Approve or adjust** the narrowed question in §5.

No large data have been downloaded, and nothing beyond these reports has been built.
