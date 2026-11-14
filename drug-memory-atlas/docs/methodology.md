# Methodology

Status: working draft, describing the methods as implemented. Results are not described here; see `reports/statistical_results/`.

## 1. Question and estimands

For a treatment-associated transcriptional program, we ask two things:

1. **Persistence:** how much of it remains after a documented drug-free interval?
2. **Composition vs state:** where lineage barcodes exist, how much of the post-treatment shift is explained by a change in clone composition (*selection*), and how much by expression change within the same clones (*within-lineage*)?

Terminology follows the master prompt (Part 1.3). A "persistent state" is one still detectable after a documented treatment-free interval. Persistence alone is not called "memory".

## 2. Data eligibility

The criteria were fixed before results were seen (`reports/data_audit/dataset_feasibility_report.md` §1). Three datasets with a verified drug-free interval are analysed:
- GSE145356 (CRC PDX, bulk, n = 3 per arm)
- Oliveira 2025 (CRC organoids, single-cell, lineage barcodes)
- GSE279162 (melanoma line, single-cell, lineage barcodes)

GSE253739 is used for lineage dynamics under sequential treatment.

## 3. Metadata harmonization

- Samples map to harmonized conditions only through the explicit rules in `config/datasets.yaml`. Each rule cites its source.
- A sample matching zero or several rules is an error, as are duplicate sample IDs.
- Durations are recorded only when documented, and are otherwise left missing.
- Original GEO metadata are kept with an `orig_` prefix.

## 4. Persistence (bulk / pseudobulk, replicate-aware)

**Effects.** Differential expression uses DESeq2 (PyDESeq2 0.5.4) on raw counts:
- β_treat = log2FC (on treatment vs reference)
- β_wd = log2FC (post-withdrawal vs reference)

**Gene level.**
- Treatment-responsive genes: FDR < 0.05, |β_treat| ≥ 1, |β_treat / SE| ≥ 3.
- A gene is **persistent** if β_wd has FDR < 0.05 and the same sign as β_treat.
- The ratio P = β_wd / β_treat is reported as secondary (decision D6).

**Profile level** (over responsive genes, using log2 CPM group-mean differences):
- **Projection:** (β_wd · β_treat) / ‖β_treat‖², the share of the treatment signature still present.
- **Cosine:** direction agreement only. A high cosine does not mean full recovery.
- **Residual fraction:** reported but treated as noise-dominated at small n (decision D5).

**Uncertainty.** Percentile bootstrap resampling tumours/replicates within each group (2,000 draws). Cells are never resampled as replicates.

**Sensitivity analyses.**
- gene-selection thresholds
- leave one replicate out
- alternative vehicle
- split-sample selection, to check for winner's curse
- other arms
- a vehicle-vs-vehicle **negative control**

## 5. Single-cell processing

- **Input:** raw UMI counts only; integer status is checked on load.
- **QC:** per-sample median ± 4 MAD on log counts and log genes, plus a high-count doublet proxy; mitochondrial % above max(median + 4 MAD, 10%). Removals are recorded by reason.
- **Depth equalisation:** cells are downsampled without replacement to a common depth before cross-condition comparison (decision D8).
- **Normalisation:** log1p(counts / depth × 10⁴).
- **Integration:** no cross-study integration. Analyses are within study.

## 6. Lineage analysis

**Clone assignment.** From expressed barcode features: top barcode ≥ 2 UMIs and ≥ 2× the second (decision D9).

**Composition.** Clone frequencies, Shannon diversity, effective clone number and top-clone fraction.

**Selection vs within-lineage** (`analysis/lineage.py`). For each gene, the mean shift D between reference (0) and later condition (1) is decomposed over clones present in both with ≥ 3 cells:

  D = Σ (w1−w0)·m0 [selection] + Σ w1·(m1−m0) [within-lineage] + remainder [clones lost or new]

**Gene-wide summary.** Each component is projected onto the total shift vector, so the three shares sum to 1.

**Uncertainty.** Clone-level bootstrap. With n = 1 sample per arm this reflects clone sampling only, not biological replication.

**Negative control.** Two sequencing lanes of the same untreated population.

## 7. Evidence levels

These rules are implemented in `analysis/evidence.py` and unit-tested.

| Level | Rule |
|---|---|
| E0 | Insufficient data or metadata |
| E1 | Treatment effect only |
| E2 | Persists after a documented withdrawal |
| E3 | E2 plus ≥ 2 biological replicates per group, FDR control and a reference |
| E4 | Persistence in ≥ 2 independent groups (lab/model), with ≥ 1 at E3 |
| E5 | E4 plus lineage or rechallenge support |

These levels are project-specific. They are not a validated standard, and none of them implies epigenetic memory or causality.

## 8. Multiple testing

Benjamini-Hochberg is applied within named families (study × contrast). Tests are never pooled across unrelated contrasts.

## 9. Software

Python 3.13, scanpy 1.11.5, anndata 0.13.4, PyDESeq2 0.5.4, statsmodels 0.15.0, gseapy 1.3.2. R 4.3.3 with SeuratObject 5.0.1, used for export only. Exact parameters for each run are in the `run_parameters.json` files. File-level provenance is in `data/processed/provenance.jsonl`.
