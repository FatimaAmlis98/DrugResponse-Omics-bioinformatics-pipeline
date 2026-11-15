# DrugResponse-Omics pipeline summary

Generated 2026-11-03 16:09 UTC by drugresponse-omics 0.1.0.dev0. All values are read from `results/tables/` at generation time.

## Data provenance

| dataset | file | release | bytes | sha256 (first 12) |
|---|---|---|---|---|
| cell_model_passports | gene_identifiers | latest at download time (recorded in manifest) | 922329 | 14b6c26a7fbb |
| cell_model_passports | model_list | latest at download time (recorded in manifest) | 145029 | 333affaa690c |
| cell_model_passports | rnaseq_all | latest at download time (recorded in manifest) | 1097983591 | a0798362739f |
| ctrp_v2 | orcestra_pset | CTRPv2 raw replicates as redistributed 2025-12-18 (Zenodo 10.5281/zenodo.17981848) | 43081734 | b81cd49b1017 |
| ctrp_v2 | raw_replicates | CTRPv2 raw replicates as redistributed 2025-12-18 (Zenodo 10.5281/zenodo.17981848) | 823603861 | a9772410cfaa |
| dai2017_subtypes | fulltext_xml | Europe PMC full-text XML; Table 1 (84 cell lines) | 177777 | 1572b45c845b |
| gdsc2 | cell_line_details | 8.5 (October 2023) | 117316 | 5520e779d254 |
| gdsc2 | fitted_dose_response | 8.5 (October 2023) | 21330376 | f950a7027be2 |
| gdsc2 | screened_compounds | 8.5 (October 2023) | 46414 | d3cbb8b59598 |
| gpl96 | annotation | GEO annot file | 4522748 | 88e0b22362ba |
| gse20271 | series_matrix | GEO series matrix | 13886248 | 711fe86a7028 |
| gse25065 | series_matrix | GEO series matrix | 24194802 | adac6710a845 |
| msigdb | go_bp | 2026.2.Hs (human, gene symbols) | 4225989 | c52dedc2e3aa |
| msigdb | hallmark | 2026.2.Hs (human, gene symbols) | 48694 | 56bba1300555 |
| msigdb | reactome | 2026.2.Hs (human, gene symbols) | 921406 | a54f00e2016a |

## Feasibility (breast lines with response and expression)

| screen | drug | compound | relation | lines | target met |
|---|---|---|---|---|---|
| GDSC2 | paclitaxel | Paclitaxel | same compound | 49 | True |
| CTRPv2 | paclitaxel | paclitaxel | same compound | 34 | True |
| GDSC2 | epirubicin | Epirubicin | same compound | 49 | True |
| CTRPv2 | epirubicin | doxorubicin | class proxy (anthracycline; within-class, cross-compound) | 36 | True |

## Discovery (GDSC2)

| drug | lines | genes tested | hits FDR<0.10 | min FDR LN_IC50 | min FDR AUC | signature basis |
|---|---|---|---|---|---|---|
| paclitaxel | 49 | 5000 | 14 | 0.037 | 0.067 | all same-sign genes (only 14 hits < 50) |
| epirubicin | 49 | 5000 | 0 | 0.108 | 0.544 | all same-sign genes (only 0 hits < 50) |

Signature lock SHA256: `080e5a7eefffa003727c88d2e50575f341ba21f221b290340c419a17c6a5b9de` (2026-11-03T16:05:23Z).

## Pathways (Hallmark prerank; sets FDR<0.25 / FDR<0.05)

| drug | ranking | sets tested | FDR<0.25 | FDR<0.05 |
|---|---|---|---|---|
| epirubicin | all_expressed | 50 | 37 | 23 |
| epirubicin | primary | 47 | 17 | 8 |
| epirubicin | tn_adjusted | 50 | 37 | 25 |
| paclitaxel | all_expressed | 50 | 21 | 15 |
| paclitaxel | primary | 47 | 13 | 4 |
| paclitaxel | tn_adjusted | 50 | 28 | 20 |

## Cross-screen replication (CTRP, full-range AUC)

| drug | CTRP compound | line set | n | signature ρ | one-sided p |
|---|---|---|---|---|---|
| paclitaxel | paclitaxel | all_ctrp | 34 | 0.643 | 0.0000 |
| paclitaxel | paclitaxel | shared | 29 | 0.605 | 0.0003 |
| paclitaxel | paclitaxel | ctrp_only | 5 | 0.800 | nan |
| epirubicin | doxorubicin | all_ctrp | 36 | 0.606 | 0.0000 |
| epirubicin | doxorubicin | shared | 30 | 0.531 | 0.0013 |
| epirubicin | doxorubicin | ctrp_only | 6 | 0.771 | nan |

## Primary hypothesis H1 (pathway > gene reproducibility)

| drug | r_gene | r_pathway | Δ | 95 % CI | random-set median r | supported |
|---|---|---|---|---|---|---|
| paclitaxel | 0.630 | 0.494 | -0.136 | -0.448 to 0.173 | 0.612 | False |
| epirubicin | 0.542 | 0.463 | -0.079 | -0.344 to 0.277 | 0.523 | False |

## Clinical cohorts (locked signature; regimen-level association)

| cohort | signature | n (pCR) | AUROC (95 % CI) | ER-adjusted OR (p) | score vs ER AUROC |
|---|---|---|---|---|---|
| GSE25065 | epirubicin | 182 (42) | 0.548 (0.440–0.652) | 0.831 (0.296) | 0.498 |
| GSE25065 | paclitaxel | 182 (42) | 0.653 (0.559–0.744) | 0.652 (0.060) | 0.845 |
| GSE20271 | epirubicin | 178 (26) | 0.555 (0.453–0.655) | 1.002 (0.994) | 0.670 |
| GSE20271 | paclitaxel | 178 (26) | 0.675 (0.575–0.771) | 0.715 (0.194) | 0.799 |

Interpretation and caveats: see `results/reports/*.md` and `docs/clinical_validation_report.md`.
