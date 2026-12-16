# Data sources

The authoritative list of URLs, releases, destination paths and licence notes is `config/datasets.yaml`. Provenance for every downloaded file (UTC download time, byte size, SHA256) is recorded in `data/manifest.csv` and summarised in `results/reports/pipeline_summary.md`. Raw files are **not** redistributed in this repository.

| Dataset | Role | Release used | Licence / terms | Primary reference |
|---|---|---|---|---|
| GDSC2 fitted dose-response, compounds, cell lines | discovery response | 8.5 (Oct 2023), `GDSC2_fitted_dose_response_27Oct23.xlsx` | Sanger terms (cancerrxgene.org/legal): non-exclusive research/education use; no redistribution or commercial resale | Yang 2013 NAR (10.1093/nar/gks1111); Iorio 2016 Cell (10.1016/j.cell.2016.06.017); IC50 model: Vis 2016 Pharmacogenomics |
| Cell Model Passports model list, gene identifiers | identifier reference | "latest" at download, 2026-11-03 (checksummed) | Cell Model Passports terms | — |
| Cell Model Passports RNA-seq `rnaseq_all_20250117.zip` | expression (all screens) | 2025-01-17 release | Cell Model Passports terms | — |
| CTRP v2 raw replicate viabilities | replication response | Zenodo 10.5281/zenodo.17981848 (2025-12-18; Mattson, Chen, Ideker) | CC BY 4.0 (record); cite CTRP primary papers | Seashore-Ludlow 2015 Cancer Discov (10.1158/2159-8290.CD-15-0235); Rees 2016 Nat Chem Biol (10.1038/nchembio.1986) |
| CTRP v2 ORCESTRA PharmacoSet | downloaded as an approved cross-check; **not used** in reported analyses (R S4 object) | Zenodo 10.5281/zenodo.3598724 | CC BY 4.0 | Smirnov 2016 Bioinformatics (PharmacoGx) |
| GSE25065 series matrix | clinical cohort | GEO | public | Hatzis 2011 JAMA (PMID 21558518) |
| GSE20271 series matrix | clinical cohort | GEO | public | Tabchy et al. 2010 |
| GPL96 annotation | probe → gene | GEO annot | public | — |
| MSigDB Hallmark, C2 Reactome, C5 GO:BP | gene sets | 2026.2.Hs | CC BY 4.0 (KEGG sets excluded) | Liberzon 2015 Cell Syst (10.1016/j.cels.2015.12.004) |
| Dai et al. 2017 Table 1 | cell-line subtypes | Europe PMC full text PMC5665029 | CC BY-NC 4.0 | Dai 2017 J Cancer 8(16):3131 (10.7150/jca.18457) |

## Derived data committed in `results/`
The MIT licence covers the code only. Tables in `results/tables/` are summary statistics computed by the pipeline; they do not contain raw GDSC2 response values or raw expression matrices. Two exceptions carry their source's terms:
- `cell_line_subtypes.csv`, columns `dai2017_*`: subtype and receptor labels transcribed from Dai et al. 2017 Table 1, reused under **CC BY-NC 4.0** (attribution required, non-commercial use only).
- `cell_line_subtypes.csv`, columns `expr_*`: log2(TPM+1) values for six marker genes in breast lines, taken from Cell Model Passports RNA-seq (release 2025-01-17) and subject to the Cell Model Passports terms.

Anyone reusing these columns must follow those terms and cite the sources above.

## Sources that were planned but not used, and why
- **DepMap portal (depmap.org):** serves an interactive bot-verification page to scripted clients. It was not circumvented. Expression comes from Cell Model Passports instead (approved amendment).
- **Original NCI CTD² CTRP archive** (`ctd2-data.nci.nih.gov/.../CTRPv2.0_2015_ctd2_ExpandedDataset/`): redirects to the root of studycatalog.cancer.gov (retired). The CTRP Zenodo redistribution is used instead.
- **Doxorubicin in GDSC2:** absent (GDSC1 only). Epirubicin is used (approved amendment).

## Access history
On 2026-11-03 the first acquisition attempt was blocked by the execution environment's network policy (proxy HTTP 403). After the owner changed the network settings, all files above were acquired with integrity checks. The full attempt log is `results/reports/acquisition_attempts.csv`.
