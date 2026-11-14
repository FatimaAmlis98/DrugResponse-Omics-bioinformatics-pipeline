# Pilot study: basal vs acquired stress-resistance genes in the yeast GI network

This folder holds the data layer and analysis package (`stressnet`) for a computational
pilot study. It asks whether *S. cerevisiae* genes required for **basal** H2O2 resistance and
genes required for **acquired** H2O2 resistance sit in different places in the global genetic
interaction (GI) network.

The folder covers the pipeline, the validated processed dataset, the tested package and one
script that runs every pre-specified test. Figures, interpretation and write-up are done elsewhere.

```
pilot-study/
├── data/raw/            downloaded inputs (git-ignored; MANIFEST.tsv + CHECKPOINT.md are tracked)
├── data/interim/        large derived matrices (git-ignored, rebuilt by build_dataset.py)
├── data/processed/      handover tables (tracked)
├── src/stressnet/       analysis package
├── scripts/             download_data.py, checkpoint_report.py, build_dataset.py, run_analysis.py
├── tests/               pytest suite
└── results/             statistics.csv, covariate_comparison.csv, go_enrichment.csv, run_log.json
```

## How to run

You need [uv](https://docs.astral.sh/uv/). It installs Python 3.12 and the exact package
versions pinned in `uv.lock`.

```bash
cd pilot-study
uv sync                                        # pinned environment
uv run python scripts/download_data.py         # ~2.1 GB; writes data/raw/MANIFEST.tsv
uv run python scripts/checkpoint_report.py     # file summaries + published-count reproduction
uv run python scripts/build_dataset.py         # data/processed/*, ~2 min, ~8 GB RAM peak
uv run pytest                                  # test suite (~1.5 min)
uv run python scripts/run_analysis.py          # results/statistics.csv
```

- **Re-downloading:** `download_data.py` skips files that are already present. Use `--force` to download everything again, then compare the new checksums with `MANIFEST.tsv`.
- **If a download fails:** the script stops and prints the file, the URL and the error. It never substitutes data.
- **Quick test:** `run_analysis.py --quick` runs 200 permutations to check that everything works. `--rebuild` rebuilds `data/processed` first.

### Open in Google Colab

Open a new notebook at <https://colab.research.google.com> and run:

```python
!git clone -b pilot-study https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline.git
%cd DrugResponse-Omics-bioinformatics-pipeline/pilot-study
!pip install -q uv && uv sync
!uv run python scripts/download_data.py
!uv run python scripts/build_dataset.py
!uv run pytest -q
!uv run python scripts/run_analysis.py
```

Run the scripts with `uv run` as shown. To use the package interactively in the notebook,
install it into Colab's own Python with `!pip install -q -e .`. This uses Colab's package
versions rather than the pinned ones. Then:

```python
import pandas as pd
from stressnet import gi, stats
gs = pd.read_csv("data/processed/gene_sets.csv", index_col=0)
```

The build needs several GB of RAM (see "How to run"). The standard Colab runtime is enough.

## Provenance of every input

All inputs were downloaded on **2026-11-14 (UTC)**. The exact timestamp, byte size and SHA-256
of every file are in [`data/raw/MANIFEST.tsv`](data/raw/MANIFEST.tsv), and the table below lists them too.
[`data/raw/CHECKPOINT.md`](data/raw/CHECKPOINT.md) gives the row counts, column names and first
rows of every file.

| file (under data/raw) | source URL | SHA-256 |
|---|---|---|
| `berry_gasch_2011/pgen.1002353.s005_TableS1.xls` | <https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1002353.s005> | `cad6e877159911cb94609e9011181f7985522b07c37a94283c6ba376dface4c7` |
| `berry_gasch_2011/pgen.1002353.s006_TableS2.xls` | <https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1002353.s006> | `bfb62eb4bb4bcc8aaf68ac78652701519b5e3dc06490b78fec3ad368fc4ed622` |
| `berry_gasch_2011/pgen.1002353.s009_TableS5.xls` | <https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1002353.s009> | `8204e07b9411a5deecbfe4b5231d66ce5e1febe04091ff73b430763617bba191` |
| `berry_gasch_2011/article.html` | <https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1002353> | `df622dc62bb82fbd9a3c210bb8476a58c672a7e37e18bbbbf6124266163863a0` |
| `berry_gasch_2011/fig2.png` | <https://journals.plos.org/plosgenetics/article/figure/image?size=large&id=10.1371/journal.pgen.1002353.g002> | `64079915b16ee2f5ecd06560785eef2a3cbdccea7c695e3d26f703da8aa3960f` |
| `costanzo2016/Data_File_S1_Raw_genetic_interaction_datasets_Pair-wise_interaction_format.zip` | <https://boonelab.ccbr.utoronto.ca/supplement/costanzo2016/data_files/Data%20File%20S1_Raw%20genetic%20interaction%20datasets%3A%20Pair-wise%20interaction%20format.zip> | `2134d990e66f754605e936d1bab70f874e264d1467c9a08534b054570fbe3775` |
| `costanzo2016/Data_File_S3_Genetic_interaction_profile_similarity_matrices.zip` | <https://boonelab.ccbr.utoronto.ca/supplement/costanzo2016/data_files/Data%20File%20S3_Genetic%20interaction%20profile%20similarity%20matrices.zip> | `e2a84a5df6fed1774a6b0cda202db104e10fe77c9cc5b7dfc912faf11a21e126` |
| `costanzo2016/Data_File_S7_Pleiotropic_gene_analysis.xlsx` | <https://boonelab.ccbr.utoronto.ca/supplement/costanzo2016/data_files/Data%20File%20S7_Pleiotropic%20gene%20analysis.xlsx> | `ab8eafa4f72abcd5b561683ef7d765edd372d2081abc0b3bd4ca1c7ca4cea4a6` |
| `sgd/SGD_features.tab` | <https://downloads.yeastgenome.org/curation/chromosomal_feature/SGD_features.tab> | `86cec2900a667930d157fd72f6b59d33b1f07e0a792df1f0f9d5114be8999341` |
| `sgd/SGD_features.README` | <https://downloads.yeastgenome.org/curation/chromosomal_feature/SGD_features.README> | `befbd275783dda3772a19a20fadc4b1d62916dfe04e436540d4d935693a49328` |
| `sgd/phenotype_data.tab` | <https://downloads.yeastgenome.org/curation/literature/phenotype_data.tab> | `3dbfdcee7de5b7acccf9bb9c2deadcf70695d73f13428af5e3cb25c7ee4d7f17` |
| `sgd/gene_association.sgd.gaf.gz` | <https://downloads.yeastgenome.org/curation/literature/gene_association.sgd.gaf.gz> | `4221be96e3eba31264bd9afca44db5a7d533289d526249b65bd870ee2147b399` |
| `sgd/go_slim_mapping.tab` | <https://downloads.yeastgenome.org/curation/literature/go_slim_mapping.tab> | `a7f75fb7c8949fa5bdeff4e5aa2f1d8834913456acb3eee1c42c0a52a18b9089` |
| `sgd/go_protein_complex_slim.tab` | <https://downloads.yeastgenome.org/curation/literature/go_protein_complex_slim.tab> | `55c8f5e9269c8b2ff4e7dbf290adff12bf3720c29f0e4f3b43f13b2776c628a0` |
| `sgd/protein_properties.tab` | <https://downloads.yeastgenome.org/curation/calculated_protein_info/protein_properties.tab> | `34621a6130b4ab79991be82e79f9990c7447864de29e2790130cbc67f2e00f1d` |
| `sgd/go-basic.obo` | <https://purl.obolibrary.org/obo/go/go-basic.obo> | `b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc` |
| `paxdb/4932-WHOLE_ORGANISM-integrated.txt` | <https://pax-db.org/downloads/5.0/datasets/4932/4932-WHOLE_ORGANISM-integrated.txt> | `5b469b0dc648210a1ae3230127361758ec3370708dc5dccf72ededd3cff2af97` |
| `costanzo2016/extracted/*` | extracted from the two Costanzo zip files by `download_data.py` | see MANIFEST.tsv |

Sources and notes:

- **Berry & Gasch 2011, *PLoS Genet* 7:e1002353 (doi:10.1371/journal.pgen.1002353):**
  - Table S1 (`s005`): basal set. Strains with a fitness defect after 2 h of 0.4 mM H2O2 with no pretreatment, q < 0.05.
  - Table S2 (`s006`): acquired sets, one column per pretreatment. Condition names are read from the file's header row.
  - Table S5 (`s009`): every measured strain. This defines which genes were screened.
  - The article HTML and Fig. 2 are kept only to check the published counts.
- **Costanzo et al. 2016, *Science* 353:aaf1420:**
  - Data File S1: pairwise ε and P-values for the NxN, ExN, ExE and DAmP screens.
  - Data File S3: GI profile similarity matrices.
  - Data File S7: pleiotropy of hub genes, used only for checks.
  - `thecellmap.org/costanzo2016/` returned HTTP 404 on 2026-11-14, so the same supplement was downloaded from the Boone lab supplement site that thecellmap links to.
- **SGD (yeastgenome.org):**
  - `SGD_features.tab`: identifier mapping.
  - `phenotype_data.tab`: essentiality.
  - `protein_properties.tab`: codon adaptation index (CAI).
  - `go_slim_mapping.tab`: GO-slim terms, used for pleiotropy.
  - `gene_association.sgd.gaf.gz` and `go-basic.obo` (from the OBO Foundry): GO enrichment.
- **PaxDb 5.0:** integrated whole-organism protein abundance for *S. cerevisiae* (taxon 4932).
- **Not downloaded:**
  - HIPHOP chemogenomic matrices (optional).
  - A measured mRNA expression dataset. CAI and protein abundance are used instead, as agreed.

## Decisions agreed with the PI

| decision | value | where |
|---|---|---|
| GI thresholds (two) | **intermediate**: ε < −0.08 or ε > +0.08, p < 0.05; **stringent**: ε < −0.12 or ε > +0.16, p < 0.05 (Costanzo 2016) | `stressnet/config.py` |
| GI screens used | NxN, ExN, ExE (essential genes via TS alleles); DAmP not used | `config.GI_SCREENS` |
| Basal set | Berry & Gasch Table S1 | `ingest.parse_basal` |
| Acquired set | union of Table S2 NaCl, heat shock (HS) and DTT columns; **tunicamycin excluded** (kept only as `acq_Tunicamycin_not_used`) | `config.ACQUIRED_CONDITIONS` |
| Overlap | genes in both sets form a third category, `both`; categories are `basal_only`, `acquired_only`, `both` | `gene_sets.csv: category` |
| Pleiotropy | option (a): diversity of SGD GO-slim biological-process terms among a gene's **negative** GI partners, at each threshold | `gi.partner_process_diversity` |
| Expression | CAI (SGD) and protein abundance (PaxDb) | `covariates.csv` |
| Random seed | `20261114`, fixed in `config.SEED`; each test gets a logged sub-seed | `results/statistics.csv: seed` |

## Validation done

- **Parsing reproduces the paper exactly.**
  - The basal set has 202 genes. The NaCl, heat shock and DTT sets have 225, 308 and 497. The union has 841 and the triple overlap has 28.
  - All seven regions of the Fig. 2A Venn diagram match.
  - Six Table S2 cells are Excel `#N/A` errors (one NaCl, three heat shock, two DTT). Their gene identities cannot be recovered, so they are counted and reported, not guessed.
  - The 28 triple-overlap genes are the same genes as in Fig. 2B.
  - See `data/raw/CHECKPOINT.md` and `tests/test_real_data.py`.
- **The thresholds reproduce Costanzo's published degrees.** For each of the 121 Data File S7 hub query strains, count the DMA array genes with ε < −0.08 and p < 0.05. This matches the published "Nonessential (DMA)-derived interaction degree" within 5% for all 121 strains (Spearman 0.9997; 47 exact). See `degree_check_vs_costanzo_S7_DMA` in `build_log.json`.
- **The permutation tests are calibrated under the null.** On random gene sets, false-positive rates fall within the 99.9% binomial bounds around 0.05 and p-values are uniform (KS test). This holds:
  - for random sets,
  - for sets biased on a binary or continuous confounder when the test matches on it,
  - for the two-set test,
  - and for a set-level statistic (within-set similarity).

  Without matching, the same confounded sets are flagged as significant in most runs, which shows the matching is what keeps the test calibrated. See `tests/test_permutation_null.py`.
- **Traceability.** Every gene with `category != none` has a `source_cells` entry giving the file, cell and original identifier it came from in `data/raw`.

## Identifier harmonisation

All identifiers are mapped to current SGD systematic ORF names (`stressnet.ids.IdMapper`).
Every row gets a status: `exact`, `alias`, `standard_name`, `ambiguous` or `unmapped`.
Unmapped and ambiguous identifiers are never dropped silently. They are listed in:

- `data/processed/id_mapping_report.csv`: every Berry & Gasch identifier. All 1,170 map, 2 of them via an alias:
  - YAL058C-A → YAL056C-A
  - YCR062W → YCR061W (TVS1)
- `data/processed/costanzo_strain_mapping.csv`: every Costanzo strain.
- `data/processed/build_log.json`: lists the 21 Costanzo strains and 17 similarity-matrix genes that are not current SGD features (deleted or merged ORFs), plus 19 unmapped Table S5 identifiers.

**Note:** the basal hit YCR062W and the acquired hit YCR061W were separate ORFs in 2011. SGD
has since merged them into one gene, TVS1, which is therefore assigned to the `both` category.
That is why the overlap is 78 genes after harmonisation, versus 77 from the raw identifiers.

## Handover tables (`data/processed/`)

**`gene_sets.csv`** has one row per gene in (Berry & Gasch hits ∪ genes screened by Berry & Gasch ∪ Costanzo GI genes). Columns:

- `standard_name`
- `basal`, `acq_NaCl`, `acq_HS`, `acq_DTT`, `acquired`, `acq_Tunicamycin_not_used`
- `category`: `basal_only`, `acquired_only`, `both` or `none`
- `screened_berry_gasch`, `in_gi_network`, `in_similarity`
- `analysis_background`: screened by Berry & Gasch **and** in the GI network. This is the default background for all tests.
- `source_cells`

**`gi_metrics.csv`** columns:

- `{neg,pos}_degree_{intermediate,stringent}`: number of distinct partner genes with a significant GI of that sign.
- `{neg,pos}_degree_frac_*`: the same degree divided by `n_partners_tested`.
- How strain pairs become gene pairs: a gene pair counts as significant if **any** tested strain pair passes (`config.GI_COLLAPSE`, alternative `"best_p"`). Self pairs are excluded.
- `sim_degree_pcc0.2`: number of genes with profile PCC > 0.2 in the global similarity network.
- `mean_sim_to_{basal_only,acquired_only,both}`: the gene's mean profile similarity to the members of each set.
- How similarity is computed: the strain-level global similarity matrix is collapsed to gene level by averaging alleles.

**`covariates.csv`** columns:

- `essential`: SGD null-allele "inviable" annotation from the systematic deletion collection.
- `essential_any_evidence`: the same annotation from any experiment type.
- `protein_abundance_ppm`, `log10_protein_abundance`: PaxDb.
- `cai`: codon adaptation index from SGD.
- `single_mutant_fitness_30C`: Costanzo; median across non-DAmP strains.
- `pleiotropy_n_terms_*`: count of distinct GO-slim biological-process terms among the gene's negative-GI partners.
- `pleiotropy_eff_terms_*`: exp(Shannon entropy) of the same distribution, i.e. the effective number of processes. It is undefined when a gene has no partners.
- `n_neg_partners_*`: number of negative-GI partners.

Note: the option (a) pleiotropy measure correlates only weakly with Costanzo's hub pleiotropy
score in Data File S7 (Spearman about 0.19 over 105 hubs; `build_log.json`). Costanzo derived
their score differently, so the two are not interchangeable.

## Package API (`src/stressnet`)

| function | purpose |
|---|---|
| `gi.gi_degree(pairs, sign, eps_threshold, p_threshold, collapse)` | negative or positive degree; thresholds are arguments |
| `gi.significant_edges`, `gi.gene_pair_table` | edge lists behind the degrees |
| `gi.within_set_similarity(sim, genes)` | mean pairwise GI profile similarity within a set |
| `gi.mean_similarity_to_set`, `gi.similarity_degree`, `gi.collapse_similarity` | similarity helpers |
| `gi.partner_process_diversity(edges, gene_terms)` | pleiotropy, option (a) |
| `stats.matched_permutation_test(set, background, statistic, covariate, ...)` | set vs covariate-matched random sets of the same size; returns empirical p, effect (observed − null mean), z, bootstrap CI |
| `stats.two_set_permutation_test(a, b, statistic, covariate, ...)` | A vs B with labels permuted within covariate strata |
| `enrichment.go_enrichment(genes, background, annotations, dag, ...)` | hypergeometric GO enrichment with a configurable background and BH q-values |
| `covariates.compare_covariates(cov, a, b, columns)` | Fisher (binary) / Mann-Whitney + Cliff's delta (continuous) |
| `ids.IdMapper` | identifier harmonisation |

`statistic` is either a per-gene `pd.Series`, in which case the set statistic is its mean, or
any callable that takes an array of genes and returns a float. Continuous covariates are
matched on quantile bins (`n_bins`, default 10). Categorical covariates are matched exactly.

## What `run_analysis.py` computes

Every test runs at both thresholds. The background is `analysis_background`. Similarity tests
use only background genes that are in the similarity matrix.

- **GI degree** (negative and positive): each of `basal_only`, `acquired_only`, `both`, `basal_all` and `acquired_all` is compared with matched random sets, and `basal_only` is compared with `acquired_only`. This is done twice, matching first on `essential` and then on `single_mutant_fitness_30C`.
- **Within-set profile similarity:** the same comparisons, matched on negative degree at the same threshold.
- **Pleiotropy** (`pleiotropy_eff_terms_*`): the same comparisons, matched on negative degree.
- **Covariate comparison** (`results/covariate_comparison.csv`): `basal_only` vs `acquired_only`, and each category vs the rest of the background.
- **GO biological-process enrichment** (`results/go_enrichment.csv`): each category vs the background, with propagated annotations, term sizes 5 to 500, and BH correction.

`results/statistics.csv` has one row per test with these columns: `observed`, `null_mean`,
`null_sd`, `effect`, `effect_z`, `ci_low`, `ci_high`, `p_value`, the set sizes, `n_dropped`,
`matched_on`, `n_perm`, `n_boot` and `seed`. The p-values are not corrected for multiple
testing; that choice is left to the analysis stage.
