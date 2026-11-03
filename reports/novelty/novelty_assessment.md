# Novelty Assessment: Drug Memory Atlas

**Status:** Phase 1 (revision 2: references verified through Crossref, key papers read in full text)
**Date:** 2026-11-03
**Companion file:** `literature_matrix.csv` (23 entries, each with a `verification_status`)

---

## 0. Method and limits

- **Starting references:** all four were confirmed through Crossref (title, journal, date, authors).
- **Full text read** (methods and data availability): Schaff 2024, Schaff 2026, Oliveira 2025 and Rehman 2021.
- **Refs 1 and 3:** the abstract, outline and table captions were read from the journal pages, enough to check the key novelty question. The full body text has not been read line by line.
- **Refs 2 and 4:** abstract level only.
- **Search scope:** targeted, not a systematic review. Before submission, a documented PubMed and Europe PMC search (queries, dates, hit counts, screening) should replace it.

## 1. Research question

> How can we distinguish a persistent treatment-associated cellular state from temporary stress responses and from changes in clonal composition, using heterogeneous public longitudinal datasets?

## 2. Starting references (verified)

| # | Reference | Status |
|---|---|---|
| 1 | Shi, Jiang, Yan. *Cellular memory after cancer therapy: persistence after drug withdrawal, maintenance across cell divisions, and responses to rechallenge.* Front Pharmacol, 2026-10-05. 10.3389/fphar.2026.1966584 | Verified; abstract, outline and tables read |
| 2 | Lopez-Gonzalez et al. *DTP cells in cancer: a scoping review…* Front Oncol, 2026-04-29. 10.3389/fonc.2026.1771061 | Verified; full text not read |
| 3 | Mfonfu et al. *Decoding drug-tolerant persister states in cancer: insights from single-cell, spatial, and computational approaches.* npj Precis Oncol, 2026-09-22 (accelerated article preview). 10.1038/s41698-026-01717-2 | Verified; abstract read |
| 4 | Russo et al. *Cancer DTP cells: from biological questions to clinical opportunities.* Nat Rev Cancer, 2024-09-02. 10.1038/s41568-024-00737-z | Verified; full text not read |

## 3. Closest existing work

**A. Conceptual framing: already published.**
- Ref. 1 reportedly defines post-treatment cellular memory by persistence after washout, maintenance across divisions, and response to rechallenge. It also organizes evidence by measured post-withdrawal outcomes.
- Its Table 1 gives operational definitions, separating acute stress, DTP state, post-treatment memory, stable non-genetic resistance and genetic resistance.
- Its Table 2 compares studies across the treatment, withdrawal, division-linked maintenance and rechallenge dimensions.
- That *is* the project's three-part framing. **The concept is not novel.**
- However, the review states explicitly that its comparison table *"is not a validated score, hierarchy, systematic review, or exhaustive evidence synthesis"*, and that the three dimensions *"indicate different strengths of support rather than mandatory diagnostic criteria."* **It does not re-analyse data or quantify persistence.** This is the space a data-driven, evidence-graded re-analysis would occupy.
- **Ref. 3** (2026) reviews experimental and computational strategies (PDX, CRISPR screens, single-cell, spatial, multi-omic and AI) for DTP states and minimal residual disease, focused on tyrosine kinase inhibitors. From its abstract, it does not propose a persistence-grading framework.

**B. Clonal selection vs plasticity with drug release, in one dataset: already published.**
- **Oliveira et al. 2025** (Cancer Research; the "Dataset C" study) used colorectal organoids with per-cell lineage barcodes and single-cell multiomics, followed *the same lineages* under drug and after drug release, and concluded:
  - targeted-drug resistance is pre-existing and heritable (clonal selection with an epigenetic memory);
  - chemotherapy resistance reflects transient plasticity.
- This is the closest single study to the project's central question.

**C. Barcoded clonal fate and heritable states: melanoma (one lab family).**
- Schaff 2024 and Schaff 2026 (WM989), Harmange 2023 ("Disrupting cellular memory", scMemorySeq) and Rewind (2021) show that pre-existing, heritable clone states predict resistance across treatments.

**D. Reversibility of the persister state.**
- Rehman 2021 (CRC PDX: a reversible, diapause-like DTP state; regrowth tumours stay sensitive on rechallenge).
- Oren 2021 (resensitization after drug removal, PC9).
- Su et al. 2026 (Nat Commun: hysteretic return after drug release).

## 4. What these studies do not establish (the remaining gap)

From the verified sources, each study answers the question **within its own system, with its own definitions and statistics**. None of the papers read:

1. applies **one operational, pre-specified evidence scale** (E0–E5) to persistence claims across independent studies;
2. reports **persistence and reversibility as effect sizes with uncertainty**, with a clear statement of which contrasts are estimable given the design (for example, GSE279162 has no on-treatment sample for its withdrawal arms);
3. **separates replicate-supported evidence** (bulk PDX, n = 3) from n = 1 single-cell evidence when making persistence calls;
4. checks whether **"persistent" programs agree in direction across independent models** (CRC organoid, CRC PDX, melanoma line) while declaring non-independence (WM989 studies).

**Checked:** Ref. 1 explicitly disclaims being a validated score or evidence synthesis. Ref. 3's abstract describes a methods review, not a framework. Neither re-analyses public data quantitatively. A full line-by-line read of both is still advised before writing the manuscript introduction.

## 5. Potential contribution

A **methodological and evidence-synthesis contribution**:
- a transparent, tested framework that turns the criteria of Ref. 1 into quantitative calls;
- applied to the three verified public datasets with withdrawal arms;
- reporting where the public evidence is strong, weak or absent.

A useful secondary output is the **audit itself**. Among 10 well-known longitudinal datasets, only 3 have a verified drug-free interval, and only 1 has biological replicates for that contrast. That is a finding about the state of public evidence.

It is not new biology, not a new barcoding method, and not a pan-cancer "drug memory atlas".

## 6. Areas of substantial overlap

- Conceptual framework: Ref. 1 and Ref. 2.
- Clonal selection vs plasticity with drug release: **Oliveira 2025**. Re-analysing its data must be presented as independent re-analysis and extension, not discovery.
- Heritable pre-existing states: the Shaffer lab melanoma studies.

## 7. Remaining uncertainties

- The full body text of Refs 1–4 (abstract and table level checked for Refs 1 and 3).
- Whether Oliveira's processed objects support replicate-level analysis (likely n = 1 per stage).
- Whether a reviewer would regard three studies with different drugs as enough for a cross-study claim. This is likely only enough for a descriptive comparison.

## 8. Novelty rating: **4 / 10**

The concept is published (Ref. 1). The single most relevant analysis has been done within one dataset (Oliveira 2025). What remains is narrow but real: a uniform, uncertainty-aware, evidence-graded re-analysis across independent designs, plus a quantified audit of what public data can and cannot support. Refs 1 and 3 were checked and do not provide such a framework, which supports the narrow gap. It would rise slightly if more replicated withdrawal datasets are found.

## 9. Recommendation: **PROCEED, NARROWED**

- **Frame the work as:** *"How much of the evidence for persistent post-treatment cell states in public data survives a uniform, replicate-aware, evidence-graded re-analysis?"*
- **Build on Ref. 1** explicitly: implement its three dimensions as quantitative, pre-specified rules. Cite it as the conceptual source, not as something we improve on.
- Present the re-analysis of Oliveira 2025 as an independent re-analysis and extension.
- **Follow the analysis plan** in `../data_audit/dataset_feasibility_report.md` §4.
