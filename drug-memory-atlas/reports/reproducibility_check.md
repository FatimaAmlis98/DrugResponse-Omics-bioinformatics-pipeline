# Reproducibility check: end-to-end Snakemake run (2026-11-14)

## What was run

```bash
snakemake -s workflows/Snakefile --directory . --cores 1 --forcerun harmonize gse145356_persistence gse145356_sensitivity gse279162_lineage gse253739_sequential oliveira_persistence pathways singlecell_sensitivity figures tests
```

- **Software:** Snakemake 9.1.1, with the stages run on Python 3.13.
- **Jobs:** all 20 jobs completed. The worker restarted once, after 15 jobs, and the run resumed with `--rerun-incomplete`.
- **What reran:**
  - all analysis stages
  - re-export of the three organoid Seurat objects with R
  - checksum re-verification of the GEO downloads
  - the figures
  - the test suite (60 tests, passed)
- **Not repeated:** streaming the 37 GB Zenodo archive. Its extracted files are present and their MD5 had been verified on extraction.

## Result

**All 49 committed result tables reproduced with identical values**. The check is `scripts/compare_to_committed.py`, which compares cell by cell; numeric values must match within 1e-9, while booleans and text must match exactly.

Three points about how that result was reached:
1. **Rounding-only differences** (<1e-14) appeared in some organoid decomposition tables on regeneration. These regenerated versions were committed during the run (commits 19dfbc8, 3c69bd9). Exact rounding can vary with the order of floating-point operations.
2. **One real non-determinism, found and fixed.** The GSE253739 clone-fate concordance gave values up to 0.03 different between a full run and the stand-alone `--concordance-only` mode, because the two drew random splits from different random-number streams. It now uses its own seeded stream, and both modes give identical values (commit fa755d3).
3. **Figures.** PNGs were byte-identical. PDFs differed only in their embedded creation date; this is now omitted, so PDFs are byte-identical across reruns.

## Per-table result

| file                                                                                      | status    |   max_abs_diff |
|:------------------------------------------------------------------------------------------|:----------|---------------:|
| reports/statistical_results/GSE145356/de_CPT_DTP_vs_CTRL.csv                              | identical |              0 |
| reports/statistical_results/GSE145356/de_CPT_REGROW_vs_DMSO.csv                           | identical |              0 |
| reports/statistical_results/GSE145356/de_CPT_RESIST_vs_DMSO.csv                           | identical |              0 |
| reports/statistical_results/GSE145356/de_DMSO_vs_SALINE.csv                               | identical |              0 |
| reports/statistical_results/GSE145356/de_FOLFIRI_REGROW_vs_SALINE.csv                     | identical |              0 |
| reports/statistical_results/GSE145356/persistence_genes.csv                               | identical |              0 |
| reports/statistical_results/GSE145356/reversibility_summary.csv                           | identical |              0 |
| reports/statistical_results/GSE145356/sensitivity.csv                                     | identical |              0 |
| reports/statistical_results/GSE253739/clone_diversity.csv                                 | identical |              0 |
| reports/statistical_results/GSE253739/clone_fate_concordance.csv                          | identical |              0 |
| reports/statistical_results/GSE253739/clone_fates.csv.gz                                  | identical |              0 |
| reports/statistical_results/GSE253739/decomposition_genes.csv.gz                          | identical |              0 |
| reports/statistical_results/GSE253739/decomposition_summary.csv                           | identical |              0 |
| reports/statistical_results/GSE253739/qc_summary.csv                                      | identical |              0 |
| reports/statistical_results/GSE253739/qc_thresholds.csv                                   | identical |              0 |
| reports/statistical_results/GSE279162/clone_diversity.csv                                 | identical |              0 |
| reports/statistical_results/GSE279162/decomposition_genes.csv.gz                          | identical |              0 |
| reports/statistical_results/GSE279162/decomposition_summary.csv                           | identical |              0 |
| reports/statistical_results/GSE279162/qc_summary.csv                                      | identical |              0 |
| reports/statistical_results/GSE279162/qc_thresholds.csv                                   | identical |              0 |
| reports/statistical_results/Oliveira2025/MSI/clone_diversity.csv                          | identical |              0 |
| reports/statistical_results/Oliveira2025/MSI/decomposition_summary.csv                    | identical |              0 |
| reports/statistical_results/Oliveira2025/MSI/full_effects.csv.gz                          | identical |              0 |
| reports/statistical_results/Oliveira2025/MSI/persistence_by_drug.csv                      | identical |              0 |
| reports/statistical_results/Oliveira2025/MSI/persistence_genes.csv.gz                     | identical |              0 |
| reports/statistical_results/Oliveira2025/MSI/qc_summary.csv                               | identical |              0 |
| reports/statistical_results/Oliveira2025/MSS_batch2/clone_diversity.csv                   | identical |              0 |
| reports/statistical_results/Oliveira2025/MSS_batch2/decomposition_summary.csv             | identical |              0 |
| reports/statistical_results/Oliveira2025/MSS_batch2/full_effects.csv.gz                   | identical |              0 |
| reports/statistical_results/Oliveira2025/MSS_batch2/persistence_by_drug.csv               | identical |              0 |
| reports/statistical_results/Oliveira2025/MSS_batch2/persistence_genes.csv.gz              | identical |              0 |
| reports/statistical_results/Oliveira2025/MSS_batch2/qc_summary.csv                        | identical |              0 |
| reports/statistical_results/Oliveira2025/clone_diversity.csv                              | identical |              0 |
| reports/statistical_results/Oliveira2025/decomposition_summary.csv                        | identical |              0 |
| reports/statistical_results/Oliveira2025/full_effects.csv.gz                              | identical |              0 |
| reports/statistical_results/Oliveira2025/persistence_by_drug.csv                          | identical |              0 |
| reports/statistical_results/Oliveira2025/persistence_genes.csv.gz                         | identical |              0 |
| reports/statistical_results/Oliveira2025/qc_summary.csv                                   | identical |              0 |
| reports/statistical_results/pathways/gsea_Melanoma_Cisplatin.csv                          | identical |              0 |
| reports/statistical_results/pathways/gsea_Melanoma_Doxorubicin.csv                        | identical |              0 |
| reports/statistical_results/pathways/gsea_Organoid_AZD.csv                                | identical |              0 |
| reports/statistical_results/pathways/gsea_Organoid_KU.csv                                 | identical |              0 |
| reports/statistical_results/pathways/gsea_Organoid_MK.csv                                 | identical |              0 |
| reports/statistical_results/pathways/gsea_Organoid_Trametinib.csv                         | identical |              0 |
| reports/statistical_results/pathways/gsea_PDX_CPT11.csv                                   | identical |              0 |
| reports/statistical_results/pathways/pathway_calls_matrix.csv                             | identical |              0 |
| reports/statistical_results/pathways/pathway_evidence_levels.csv                          | identical |              0 |
| reports/statistical_results/sensitivity_singlecell/decomposition_drop_dominant_clones.csv | identical |              0 |
| reports/statistical_results/sensitivity_singlecell/organoid_persistence_grid.csv          | identical |              0 |
