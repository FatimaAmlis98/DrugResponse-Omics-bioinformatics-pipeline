# Drug Memory Atlas (working title)

A reproducible computational study of whether public longitudinal cancer datasets can separate:

- **persistent** treatment-associated cell states
- **reversible** cell states
- **clonal selection**

**Current stage:** the literature and dataset feasibility audit. No analysis code yet. See [`PROJECT_STATUS.md`](PROJECT_STATUS.md).

## Reports
- [Novelty assessment](reports/novelty/novelty_assessment.md)
- [Literature matrix](reports/novelty/literature_matrix.csv)
- [Dataset feasibility report](reports/data_audit/dataset_feasibility_report.md)
- [Dataset manifest](reports/data_audit/dataset_manifest.csv)

The audit was verified against the GEO sample metadata (`reports/data_audit/geo_sample_tables/`), the papers' full-text methods, Zenodo, figshare and Crossref. Each entry carries a `verification_status`.

To rebuild the GEO metadata tables:

```bash
python scripts/audit_geo_metadata.py GSE253739 GSE279162 GSE145356
```
