# Installation

**Requirements:** Python 3.11 (3.12 supported by the package metadata, but development and testing used 3.11.18), about 6 GB of free disk for raw data and caches, and network access to the hosts listed in `docs/data_sources.md`.

## Option A: uv (recommended for development)
[uv](https://docs.astral.sh/uv/) installs Python 3.11 (`.python-version`) and the versions locked in `uv.lock`:
```bash
git clone https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline.git
cd DrugResponse-Omics-bioinformatics-pipeline
uv sync --extra dev --extra workflow
uv run pytest -q
```
`uv.lock` is the development lock and is updated by Dependabot. The exact environment that produced the reported results is the frozen `requirements-lock.txt` (see below).

## Option B: virtual environment with pip (used to produce the reported results)
```bash
git clone https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline.git
cd DrugResponse-Omics-bioinformatics-pipeline
python3.11 -m venv .venv
.venv/bin/pip install -e ".[dev,workflow]"
```
For the exact versions used to produce the reported results:
```bash
.venv/bin/pip install -r requirements-lock.txt && .venv/bin/pip install -e . --no-deps
```

## Option C: conda
```bash
conda env create -f environment.yml
conda activate drugresponse-omics
```

## Check the installation
```bash
.venv/bin/pytest -q          # synthetic-data tests; no downloads
.venv/bin/drugresponse-omics --help
```

## Notes
- Raw data are downloaded by the pipeline itself (`drugresponse-omics acquire`). They are never committed.
