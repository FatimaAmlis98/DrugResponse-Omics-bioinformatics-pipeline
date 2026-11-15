# Data directory

Raw and processed data are **not** under version control (see `.gitignore`). Only this
README and the provenance manifest are tracked.

| Folder | Contents |
|---|---|
| `raw/` | Files exactly as downloaded by `drugresponse-omics acquire`. Never edited in place. |
| `processed/` | Harmonised, filtered matrices produced by the pipeline. Re-creatable from `raw/`. |
| `external/` | Reference resources (gene-set collections, identifier maps). |
| `manifest.csv` | One row per downloaded file: source URL, release, download date (UTC), size, SHA256, license note. Created by the acquisition step. |

## Rules
1. Every file used by an analysis must have a row in `manifest.csv`. Analyses refuse to run on files without one.
2. Restricted datasets (GDSC terms in particular) must not be redistributed. Do not commit them or attach them to releases.
3. Synthetic data used in tests lives in `tests/`, is generated in code, and is labelled `SYNTHETIC` in every column header or file name. It is never written here.

## Licences (summary; see `docs/data_sources.md`)
- **GDSC**: Sanger terms (cancerrxgene.org/legal): non-exclusive, non-transferable, research and education use; no commercial resale.
- **DepMap**: DepMap-generated data generally CC BY 4.0; confirm the per-file terms on the download panel.
- **CTRP v2**: NCI CTD² public data.
- **GEO**: public NCBI data; cite the originating study.
