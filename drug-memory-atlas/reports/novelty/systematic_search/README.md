# Documented literature search (Europe PMC)

**Run:** 2026-11-14 by `scripts/systematic_search.py`. Exact queries, hit counts and retrieval times are in `queries.csv`.

**Database.** Europe PMC REST API, which covers PubMed/MEDLINE, PMC and preprint servers (bioRxiv, medRxiv, Research Square).

**Limits.**
- Publication years 2015–2026.
- Every concept group must match the **title or abstract** (`TITLE_ABS`), not the full text. A first run without this restriction returned 1,400–9,900 hits per query, including thousands of full-text-only matches; it was discarded.

## Queries (concept groups combined with AND)

| ID | Concepts | Hits |
|---|---|---|
| Q1 | persister / drug tolerance × withdrawal / holiday / rechallenge / reversibility / regrowth × single-cell | 33 |
| Q2 | lineage tracing / barcoding × cancer × resistance / persister / tolerance × single-cell | 148 |
| Q3 | cellular / transcriptional / epigenetic / drug memory × cancer × withdrawal / rechallenge / drug-free | 22 |
| Q4 | clonal selection / pre-existing × cell state / plasticity / adaptive × cancer × resistance × lineage tracing | 12 |
| Q5 | persister / drug tolerance × re-analysis / meta-analysis / public data / framework × withdrawal / reversibility | 7 |

All hits were retrieved; none was truncated.

## Flow

| Step | Records |
|---|---|
| Retrieved (5 queries) | 222 |
| Unique after de-duplication (DOI, else PMID, else title) | 199 |
| Excluded at title/abstract level (bacterial persistence, stem-cell biology, microenvironment, general reviews, unrelated methods) | 161 |
| Already in the literature matrix | 15 |
| **New and relevant** | 23 records = **17 studies** (6 preprint/published duplicates) |
| Added to `../literature_matrix.csv` as L24–L31 (the closest 8) | 8 |

Per-record decisions with reasons are in `screening.csv`.

**About the keyword pre-screen.** It (`shortlist` column in `records.csv.gz`) flagged only 12 records. Most relevant studies were found by **reading all 199 titles**, so the pre-screen was not used to exclude anything.

## What the search changed

1. **Cross-study integration of public persister data exists.**
   - PanDTP-12 (L24; 5 GEO datasets) and an NSCLC spheroid "persistence signature" (L25).
   - Both characterise the **on-drug** drug-tolerant state. Neither quantifies how much of a treatment state remains after a documented drug-free interval.
2. **Methods separating clonal selection from state change exist:**
   - TraCSED (L26)
   - a barcode phenotype-dynamics framework (L27, Nature Communications 2025)
   - scStateDynamics (L28)
   - longitudinal ClonTracer work (L31)

   The shift-share decomposition used here is therefore **not a methodological novelty**. Its value is as a simple, assumption-light identity applied uniformly across studies.
3. **Independent support for two of our caveats.** An untreated-control re-analysis (L29) shows that most "pre-treatment prediction" of drug survival is general growth fitness. This independently supports two points:
   - our emphasis on missing time-matched controls;
   - the general-fitness reading of GSE253739 clone fates.
4. **Convergent evidence and a candidate dataset.** Post-chemotherapy gastro-oesophageal organoids (L30, preprint) retain a **sustained NF-κB down-regulation** that clonal composition does not explain. This converges with the PDX E3 result (TNF-α/NF-κB persistently down after CPT-11), and L30 is a candidate additional dataset (data access not yet checked).

## Limits of this search

- **One database, five queries.** No citation chasing, and no grey literature beyond preprint servers indexed by Europe PMC.
- **Single screener.** Screening was done by one screener (the analysis agent), at title/abstract level; full texts of new studies were not read.
- **Terminology bias.** Records that use other wording (for example, "dormancy" without "persister") may be missed.
