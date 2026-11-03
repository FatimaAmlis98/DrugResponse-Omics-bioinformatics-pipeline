# Data sources

The authoritative list of URLs, releases and destination paths is `config/datasets.yaml`. Provenance of downloaded files (date, size, SHA256) is recorded in `data/manifest.csv`.

| Dataset | Provider | Release | Licence / terms (to re-confirm at download) | Primary reference |
|---|---|---|---|---|
| GDSC2 | Wellcome Sanger Institute | 8.5 (Oct 2023) | Sanger terms: non-exclusive, non-transferable research/education use; no commercial resale | Yang 2013 NAR; Iorio 2016 Cell; Vis 2016 (IC50 model) |
| Cell Model Passports | Wellcome Sanger Institute | latest at download | CMP terms | — |
| DepMap / CCLE | Broad Institute | pinned at Phase 2 | DepMap-generated data generally CC BY 4.0; per-file terms on the download panel | Ghandi 2019 Nature |
| CTRP v2 | Broad / NCI CTD² | 2015 expanded dataset | NCI CTD² public data | Seashore-Ludlow 2015; Rees 2016 |
| GSE25065 | NCBI GEO | series matrix | public; cite study | Hatzis 2011 JAMA |
| GSE20271 | NCBI GEO | series matrix | public; cite study | Tabchy 2010 |
| GPL96 annotation | NCBI GEO | annot file | public | — |

**Access status on 2026-11-03:** all of the hosts above were blocked by the execution environment's proxy (see `results/reports/acquisition_attempts.csv`).
