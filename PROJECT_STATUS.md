# Project Status

**Last updated:** 2026-11-03

## Completed
- **Phase 0:** inspected the repository. It was empty: no files, no prior commits, branch `quirky-bell-n8w41z`. Python 3.13 is available; scanpy and the other analysis packages are not installed yet.
- **Phase 1 (preliminary):** novelty assessment and literature matrix.
- **Phase 2 (preliminary):** dataset manifest and feasibility report.

## Current phase
User **approved the narrowed research question** (feasibility report §5) on 2026-11-03.
Waiting for network access to GEO, Zenodo, Europe PMC and doi.org to verify dataset designs. No large downloads until then.

## Files created
- `reports/novelty/novelty_assessment.md`
- `reports/novelty/literature_matrix.csv` (22 rows)
- `reports/data_audit/dataset_manifest.csv` (12 rows)
- `reports/data_audit/dataset_feasibility_report.md`
- `README.md`, `.gitignore`, `PROJECT_STATUS.md`

## Tests run
None yet. No code has been written.

## Outstanding issues
1. **The network policy blocks GEO, Zenodo, Europe PMC and doi.org.** All findings come from web-search snippets and are marked PARTIAL or NOT VERIFIED.
2. Starting reference 3 (10.1038/s41698-026-01717-2) was not found. Reference 4 was not checked.
3. The Dataset C DOI (10.1158/0008-5472.CAN-25-0999) was not found; the Zenodo record was not reachable.
4. No dataset has a verified drug-free interval yet.

## Next recommended action
1. Allow `ncbi.nlm.nih.gov`, `ebi.ac.uk`, `zenodo.org` and `doi.org` in the environment's network settings.
2. Re-run the audit against the real GEO sample tables (metadata only, small files).
3. ~~Decide on the narrowed research question~~ Done: approved.
