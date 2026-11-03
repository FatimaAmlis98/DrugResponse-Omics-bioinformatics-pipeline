# Installation

**Requirements:** Python 3.11 (3.12 supported by the package metadata, but development and testing used 3.11.18), about 6 GB of free disk for raw data and caches, and network access to the hosts listed in `docs/data_sources.md`.

## Option A: virtual environment (used for development)
```bash
git clone https://github.com/FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline.git
cd "DrugResponse-Omics-bioinformatics-pipeline/bioinfo repo"
python3.11 -m venv .venv
.venv/bin/pip install -e ".[dev,workflow]"
```
For the exact versions used to produce the reported results:
```bash
.venv/bin/pip install -r requirements-lock.txt && .venv/bin/pip install -e . --no-deps
```

## Option B: conda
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
- The project directory name contains a space (`bioinfo repo`). Quote it in shell commands.
- Raw data are downloaded by the pipeline itself (`drugresponse-omics acquire`). They are never committed.
