# Phase 0: environment and project initialisation report

**Date:** 2026-11-03. **Status: PASSED, with one deviation and one environment limitation.**

## Environment (observed)

| Item | Value |
|---|---|
| Execution environment | Managed cloud container (ephemeral) |
| OS | Ubuntu 24.04.5 LTS, Linux 6.18 x86_64 |
| CPUs / RAM | 4 / 15 GiB |
| Free disk at start | 31 GB (29 GB after environment install) |
| System Python | 3.13.18 (`/usr/local/bin/python3`) |
| Project Python | **3.11.18** (`/usr/bin/python3.11`) in `.venv/` |
| Git | 2.43.0 |
| Conda | not installed; `environment.yml` provided as an alternative |

## Installed key packages (exact versions in `requirements-lock.txt`)
pandas 3.1.0, numpy 2.4.6, scipy 1.17.1, statsmodels 0.15.0, scikit-learn 1.9.1, matplotlib 3.11.2, seaborn 0.13.2, GEOparse 2.0.4, gseapy 1.3.2, requests 2.34.2, requests-cache 1.3.3, PyYAML 6.0.3, pytest 9.2.0, snakemake 9.27.1, openpyxl 3.1.5, jupyter 1.1.1, mygene 3.2.2, ruff 0.17.3.

## Commands executed
```bash
python3.11 -m venv .venv
.venv/bin/pip install pandas numpy scipy statsmodels scikit-learn matplotlib seaborn GEOparse gseapy requests pyyaml pytest snakemake openpyxl jupyter mygene requests-cache ruff
.venv/bin/pip install -e ".[dev]"
.venv/bin/pip freeze > requirements-lock.txt
.venv/bin/pytest -q
.venv/bin/ruff check src tests
```

## Files created
- `README.md`, `LICENSE` (MIT), `CITATION.cff`, `CHANGELOG.md`, `pyproject.toml`, `environment.yml`, `requirements-lock.txt`, `.gitignore`
- `config/project.yaml`, `config/drugs.yaml`, `config/datasets.yaml`
- `data/README.md` and the `data/{raw,processed,external}` folders
- `src/drugresponse_omics/` package skeleton
- the `tests/`, `workflows/`, `notebooks/`, `results/`, `docs/` and `manuscript/` folders

## Deviations and limitations
1. **Git repository location.** The working directory was already an empty Git repository connected to the user's GitHub repo (`FatimaAmlis98/DrugResponse-Omics-bioinformatics-pipeline`), on branch `great-pascal-tz115c`. The project directory `bioinfo repo/` was created **inside** it, and no nested repository was initialised, because a nested repository would not be pushable. Nothing pre-existing was overwritten: the repository had no commits and no files.
2. **Directory name contains a space.** This is kept as specified. Shell commands must quote it (`cd "bioinfo repo"`). Snakemake is run from inside the directory, so its rules use relative paths.
3. **Network policy (blocking).** Only package registries (PyPI, conda-forge) and GitHub are reachable from the container. The data hosts (cog.sanger.ac.uk, www.cancerrxgene.org, cellmodelpassports.sanger.ac.uk, depmap.org, ctd2-data.nci.nih.gov, ftp.ncbi.nlm.nih.gov, www.ncbi.nlm.nih.gov) and literature hosts (biorxiv.org, academic.oup.com, nature.com, Europe PMC, Crossref) return HTTP 403 at the proxy. The literature search therefore used a separate web-search service (abstract level), and data acquisition is blocked (see `results/reports/data_feasibility_report.md`).

## Tests
15 unit tests passed (`pytest -q`) and `ruff check` passed. All tests use **synthetic** data generated in `tests/conftest.py`.
