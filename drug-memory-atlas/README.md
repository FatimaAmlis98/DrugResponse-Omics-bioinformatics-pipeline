# Drug Memory Atlas

An evidence-graded re-analysis of whether treatment-induced cancer cell states **persist after the drug is removed**, and whether post-treatment shifts reflect **clonal selection** or **within-lineage state change**, using public longitudinal data.

> **Scope, honestly stated.** Of 10 audited datasets, 3 have a verified drug-free interval, and only 1 (a CRC PDX) has biological replicates. Single-cell results are exploratory (n = 1 per condition). See [Limitations](#limitations).

## Main results

| Question | Result | Evidence |
|---|---|---|
| How much of the on-treatment signature remains after withdrawal? | CRC PDX, CPT-11: **0.14** (95% CI 0.01–0.29). Organoids: about 0 to 0.9, depending on drug **and** line | E3 (PDX); E2 (organoids) |
| Is the post-treatment shift clonal selection or state change? | Selection explains at most 0.27 of the expression shift (CoCl2: 0.53), even when clone diversity collapses | Exploratory |
| Do pathways persist across independent studies? | **No pathway** persists in the same direction across studies, once a global expression shift is corrected | E3 at most |
| Same-drug rechallenge? | No dataset has RNA after rechallenge. At the clone level, cisplatin → cisplatin selects like switching drugs. | Exploratory |

Details:
- per-study notes in `reports/statistical_results/*/README.md`
- figures in `reports/figures/` (legends in `figure_legends.md`)
- the draft manuscript in `reports/manuscript/manuscript_draft.md`

## Repository layout

This project lives in the `drug-memory-atlas/` folder of the repository, next to the separate DrugResponse-Omics pipeline in `bioinfo repo/`. Run every command below from inside it:

```bash
cd drug-memory-atlas
```


```
config/datasets.yaml        condition dictionary (every mapping cites its source)
src/drug_memory_atlas/      package: data, preprocessing, analysis, statistics, visualization, CLI
scripts/                    one script per analysis stage (each writes a run_parameters.json)
workflows/Snakefile         the full pipeline with explicit inputs and outputs
app/                        Streamlit app (reads result files only)
tests/                      unit and app smoke tests
reports/                    audit, results, figures, manuscript
docs/                       methodology and analysis-decision log (D1-D17)
data/                       raw/interim/processed data (not committed)
```

## Installation

Python ≥ 3.12 is required (the pinned `anndata` needs 3.12; developed on 3.13, tested in CI on 3.12).

```bash
python -m pip install -e ".[analysis,app,dev]"
```

The organoid data are R Seurat objects, so exporting them also needs R with SeuratObject. On Ubuntu:

```bash
sudo apt-get install -y r-base-core r-cran-seuratobject r-cran-matrix
```

## Running

Run the tests and the linter:

```bash
pytest
```

```bash
ruff check .
```

Run individual stages (examples):

```bash
python -m drug_memory_atlas.cli audit GSE145356 GSE279162 GSE253739
```

```bash
python -m drug_memory_atlas.cli download --dataset GSE145356
```

```bash
python -m drug_memory_atlas.cli harmonize --dataset GSE145356
```

```bash
python scripts/run_gse145356_persistence.py
```

Or run the whole pipeline with Snakemake (it reruns only what is out of date). A full rerun on 2026-11-14 reproduced all 49 result tables exactly; see `reports/reproducibility_check.md`. To check a rerun yourself, use `python scripts/compare_to_committed.py`.

```bash
snakemake -s workflows/Snakefile --directory . --cores 1
```

**Resources.**
- The single-cell stages need up to about 10 GB of RAM.
- The organoid data are streamed from a 37 GB Zenodo archive, and only about 5 GB is kept (`scripts/stream_extract_archive.py`).
- Exporting the 2.4 GB MSS batch 2 Seurat object needed more than 15 GB of RAM, so a temporary swap file was used (decision D14).

Launch the app:

```bash
streamlit run app/Home.py
```

## Data sources

| Dataset | Source | Licence / access |
|---|---|---|
| GSE145356 (CRC PDX, Rehman et al. 2021) | GEO | public |
| GSE279162, GSE253739 (WM989 melanoma, Schaff et al.) | GEO; barcodes in the GEO matrices | public |
| Oliveira et al. 2025 (CRC organoids) | Zenodo 11058999 (processed); EGA EGAD50000001495 (raw) | CC-BY-4.0; raw data controlled |
| MSigDB Hallmark 2024.1 | Broad Institute | as per MSigDB terms |

Every downloaded or derived file is recorded with its source URL and SHA-256 in `data/processed/provenance.jsonl`.

## Limitations

- **Small samples:** n = 1 sample per condition in all single-cell data, and no time-matched untreated controls.
- **PDX batches:** the PDX on-treatment and regrowth contrasts come from different sequencing batches (within-batch contrasts, decision D4).
- **Different drugs:** studies use different drugs, so cross-study comparison is descriptive.
- **Project-specific scale:** the evidence scale (E0–E5) is specific to this project; no level implies epigenetic memory or causality.

The full list is in `docs/methodology.md` and in each results README.

## Status

See [`PROJECT_STATUS.md`](PROJECT_STATUS.md).
