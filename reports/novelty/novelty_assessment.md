# Novelty Assessment: Drug Memory Atlas

**Status:** PRELIMINARY, Phase 1 (Parts 1–2 of the master prompt)
**Date:** 2026-11-03
**Companion file:** `literature_matrix.csv`

---

## 0. How this assessment was done, and its limits

This cloud session could **not** reach PubMed, PMC, Europe PMC, GEO, Zenodo, bioRxiv, doi.org or any journal site directly (the network policy blocks them). All evidence comes from **web-search result snippets**. In practice this means:

- No full text was read. Statements about a paper's content come from abstracts or snippets.
- Each row of `literature_matrix.csv` has a `verification_status` column. Treat anything marked `PARTIAL` or `NOT VERIFIED` as a lead, not a fact.
- Two of the four starting references could not be confirmed at all (see §2). Do not cite them until they are resolved.
- The search was targeted, not systematic. A proper review would run documented PubMed, Europe PMC and bioRxiv queries with counts and screening. That should be redone once network access is granted.

---

## 1. Research question

> How can we distinguish a persistent treatment-associated cellular state from temporary stress responses and from changes in clonal composition, using heterogeneous public longitudinal datasets?

## 2. Status of the four starting references

| # | DOI | Status |
|---|---|---|
| 1 | 10.3389/fphar.2026.1966584 | **Partly confirmed.** The title and a summary appear on a third-party aggregator; the journal page was not reached. |
| 2 | 10.3389/fonc.2026.1771061 | **Confirmed** (Frontiers URL and PMC13167582 appeared in search results). |
| 3 | 10.1038/s41698-026-01717-2 | **Not found** in two searches. It may be very recent or mis-cited. Do not cite yet. |
| 4 | 10.1038/s41568-024-00737-z | **Not checked** in this session. |

## 3. Closest existing work and what it already does

**A. Conceptual frameworks (reviews).**
- Ref. 1 (Frontiers in Pharmacology, 2026) reportedly *defines* "post-treatment cellular memory" as a state still detectable after adequate washout that shapes later response. It also organizes the literature by **measured post-withdrawal outcomes** rather than by markers.
- **This is almost exactly the project's conceptual framing.** The idea of separating persistence, reversibility and rechallenge is therefore *not* new.
- Ref. 2 (scoping review, 2026) documents inconsistent DTP definitions and notes that DTPs are usually defined by recovery after the drug is stopped.

**B. Separating clonal selection from within-lineage state change (barcode + scRNA-seq).**
- Schaff et al. 2024 (Cell Systems; GSE253739), Schaff et al. 2026 (Cell Genomics; GSE279162), Harmange et al. 2023 (Nat Commun, "Disrupting cellular memory"), Oren et al. 2021 (Nature; Watermelon), Chang et al. 2022 (Cancer Discovery), the glioblastoma lineage study (Genome Biology 2020), MeRLin (Mol Cancer 2026) and CAPTURE (Cell Discovery 2022).
- Each of these already separates **pre-existing clonal selection** from **induced or adaptive states** *within its own system*.
- Harmange et al. specifically measure heritable ("memory") transcriptional states across cell divisions.

**C. Reversibility after the drug is removed.**
- The 2026 Nature Communications "sequential transcriptional waves" study reports a hysteretic path: cells return to a sensitive state by a different route after release.
- Oren et al. report rapid resensitization after drug removal. Rehman et al. 2021 (Cell) show a reversible diapause-like DTP state in colorectal cancer.

## 4. What these studies do not establish (the candidate gap)

Based on the snippets, I found **no** published work that:

1. Applies one **pre-registered, operational evidence scale** (for example E0–E5) to persistence claims **across several independent studies**.
2. Requires **time-matched untreated controls** and **replicate-aware (pseudobulk) statistics** before calling a state "persistent", and reports a persistence ratio with replicate-level bootstrap confidence intervals.
3. Re-analyses existing barcode datasets to **split** a post-treatment shift into its clonal-composition part and its within-lineage part with the same method in every study.
4. Checks cross-study reproducibility while explicitly accounting for **non-independence** between datasets (shared lab, shared cell line).

**Caution:** absence from search snippets is not proof of absence. Ref. 3 (unverified, "single-cell, spatial and computational approaches") may cover parts of points 2–3.

## 5. Potential contribution

At most, the contribution would be **methodological**:

- An open, tested framework (an evidence scale plus a reproducible pipeline) that turns the conceptual criteria of Ref. 1 into quantitative, uncertainty-aware calls.
- Applying it to a small number of well-designed public datasets.

It is **not** a new biological discovery, **not** a new atlas of "drug memory", and **not** a new barcoding method.

## 6. Areas of substantial overlap

- **Conceptual framing:** strong overlap with Ref. 1 and Ref. 2.
- **Clonal selection vs state:** strong overlap with the Shaffer and Raj lab melanoma work (WM989), Oren 2021 and Chang 2022.
- **Reversibility and hysteresis:** overlap with the 2026 Nat Commun study.
- **A dashboard or atlas** is not, by itself, a scientific contribution.

## 7. Remaining uncertainties

- The content of Ref. 1 and whether it already proposes quantitative criteria.
- Whether Ref. 3 exists and whether it already offers a computational persistence framework.
- Whether **any** public single-cell dataset contains a verified drug-free interval with a time-matched untreated control. This is the critical uncertainty; see the feasibility report.

## 8. Novelty rating: **4 / 10 (provisional)**

**Justification:** the biology and the conceptual framing are well covered, and several lineage-tracing studies already separate selection from state within their own systems. The remaining room is a rigorous, cross-study, evidence-graded *method*. That room is narrow but real. Two things could still lower the score: Ref. 3 turning out to be such a framework, or the data being too thin to apply one. The score could rise to about 6 if three or more independent datasets with verified withdrawal arms exist.

## 9. Recommendation: **NARROW, then decide**

- Reframe the project from a "Drug Memory Atlas" to **"An evidence-graded framework for persistence, reversibility and clonal selection in public longitudinal cancer data"**.
- Make the contribution the method, and treat each dataset as a transparent case study.
- **Do not proceed** to large downloads until direct GEO access confirms which datasets actually contain a drug-free interval (see `../data_audit/dataset_feasibility_report.md`).
- If fewer than two independent datasets with verified withdrawal arms exist, change the question to **clonal selection vs within-lineage state change in barcoded melanoma data** and drop the persistence and rechallenge claims.
