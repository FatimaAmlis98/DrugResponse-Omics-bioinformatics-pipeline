# Phase 2: dataset acquisition and feasibility audit

**Date:** 2026-11-03. **Status: BLOCKED. The audit could not be run on real data.**

## 1. What happened

`drugresponse-omics acquire` tried all 10 configured files. **All 10 failed**. The full log is in [`acquisition_attempts.csv`](acquisition_attempts.csv).

| Dataset | Host | Outcome |
|---|---|---|
| GDSC2 release 8.5 (fitted, compounds, cell lines) | cog.sanger.ac.uk | Proxy HTTP 403 (host not allowed) |
| Cell Model Passports model list | cog.sanger.ac.uk | Proxy HTTP 403 |
| DepMap Model.csv and expression | depmap.org | Release not yet pinned; host also returns proxy 403 (manual probe) |
| CTRP v2 expanded dataset | ctd2-data.nci.nih.gov | Proxy HTTP 403 |
| GSE25065, GSE20271 series matrices; GPL96 annotation | ftp.ncbi.nlm.nih.gov | Proxy HTTP 403 |

`drugresponse-omics audit` then refused to run, with exit code 3, because no file is registered in `data/manifest.csv`. This is the intended behaviour: the pipeline never analyses unregistered data.

**Consequently, the following required outputs do not exist yet:** `dataset_summary.csv`, `drug_coverage.csv`, `cell_line_overlap.csv`, `clinical_cohort_summary.csv`, `cell_line_mapping.csv`, `drug_mapping.csv`. No placeholder numbers were written.

## 2. What is ready

- `acquisition.py` handles:
  - retries with exponential backoff;
  - `.part` files with Content-Length completeness checks;
  - a size threshold (1 GB) that requires `--allow-large`;
  - fail-fast on proxy 403;
  - an attempt log and manifest registration with SHA256.
- `data_manifest.py` provides the provenance manifest and the `require_in_manifest` guard, which also re-verifies checksums.
- `harmonization.py` maps cell lines by Sanger ID → COSMIC → RRID → normalised name. Unmatched and ambiguous lines are kept and labelled. Compounds are matched by exact normalised name or synonym only; all hits are listed for curation.
- `audit.py` produces all Phase 2 tables. It computes:
  - per-drug breast coverage with matched expression;
  - missing-response percentage and duplicates;
  - minimum detectable |ρ|;
  - GDSC2–CTRP shared and CTRP-only lines;
  - GEO cohort field inventory (response, regimen and ER fields with value counts).
- **Tested end to end on a synthetic project with known ground truth** (`tests/test_audit.py`).

## 3. What we can and cannot say before seeing data

From the literature, abstract-level only:
- GSE25065 has n=198 in the validation cohort and a **sequential taxane → anthracycline** regimen.
- GSE20271 comes from a randomised **paclitaxel→FAC vs FAC** trial. Sample counts in secondary sources disagree.
- **Neither cohort contains a doxorubicin-free arm.** No clinical analysis here can be doxorubicin-specific.

Power, as a planning figure only, using the Fisher-z approximation with α=0.05 and 80 % power:

| n breast lines | min detectable \|ρ\| |
|---|---|
| 15 | 0.67 |
| 20 | 0.59 |
| 30 | 0.49 |
| 40 | 0.43 |

At genome-wide FDR the detectable effect is larger still. **The actual number of breast lines per drug in GDSC2 and CTRP is unknown until the audit runs**, and no estimate is substituted here.

## 4. Decision

**Phase 2 has not passed.** No drug selection, go/no-go or downstream phase can proceed until the data hosts are reachable.

### Options to unblock (needs user action)
1. **Allow these hosts** in the cloud environment's network settings (Network access → Allowed domains, keeping package managers allowed):
   - `cog.sanger.ac.uk`
   - `www.cancerrxgene.org`
   - `cellmodelpassports.sanger.ac.uk`
   - `depmap.org`
   - `storage.googleapis.com` (DepMap signed download URLs; currently reachable)
   - `ctd2-data.nci.nih.gov`
   - `ftp.ncbi.nlm.nih.gov`
   - `www.ncbi.nlm.nih.gov`
   - optional, for literature full texts: `www.biorxiv.org`, `pubmed.ncbi.nlm.nih.gov`, `www.ebi.ac.uk`
   
   Then re-run:
   ```bash
   cd "bioinfo repo" && .venv/bin/drugresponse-omics acquire && .venv/bin/drugresponse-omics audit
   ```
2. **Run acquisition on your own machine** and copy the files into `data/raw/` at the paths in `config/datasets.yaml`. The manifest still records checksums. This needs a small `register` command, which is not yet written.

Expected download sizes (not verified; checked by HEAD request at run time): the DepMap expression matrix and the CTRP zip are each likely several hundred MB. Anything over 1 GB will stop and ask for approval.
