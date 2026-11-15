"""Compare GSE20271 (GEO) with the trial publication (Tabchy et al. 2010).

Published values are transcribed from Tabchy A et al., Clin Cancer Res 16(21):5351-5361
(doi 10.1158/1078-0432.CCR-10-1265), author manuscript PMC4181852, Table 1 ("Clinical
characteristics of the 178 patients by treatment received ...") and Results text, read via
NCBI E-utilities on 2026-11-06. GEO values are computed from the manifest-registered
series matrix. Writes results/tables/gse20271_publication_check.csv.
"""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

PUBLISHED = {
    "patients_enrolled_randomised": 273,
    "randomised_T/FAC": 138,
    "randomised_FAC": 135,
    "analysed_with_response_and_genomic_prediction": 178,
    "received_T/FAC": 91,
    "received_FAC": 87,
    "pCR_received_T/FAC": 19,
    "pCR_received_FAC": 7,
    "ER_positive": 49 + 49,
    "ER_negative": 42 + 38,
    "HER2_overexpressed": 16 + 10,
}


def main() -> None:
    from drugresponse_omics.audit import parse_geo_series_matrix
    from drugresponse_omics.config import load_config
    from drugresponse_omics.data_manifest import require_in_manifest

    cfg = load_config(ROOT / "config" / "project.yaml")
    _, s = parse_geo_series_matrix(require_in_manifest(cfg.path("manifest"), "gse20271",
                                                       "series_matrix", cfg.root))
    arm = s["treatment received (1=fac, 2=t/fac)"]
    pcr = s["pcr or rd"] == "pCR"
    geo = {
        "analysed_with_response_and_genomic_prediction": len(s),
        "received_T/FAC": int((arm == "2").sum()),
        "received_FAC": int((arm == "1").sum()),
        "pCR_received_T/FAC": int((pcr & (arm == "2")).sum()),
        "pCR_received_FAC": int((pcr & (arm == "1")).sum()),
        "ER_positive": int((s["er status"] == "P").sum()),
        "ER_negative": int((s["er status"] == "N").sum()),
        "HER2_overexpressed": int((s["her 2 status"] == "P").sum()),
    }
    rows = [{"quantity": k, "published": v, "geo": geo.get(k, "not in GEO"),
             "match": (geo[k] == v) if k in geo else "n/a (pre-genomic attrition)"}
            for k, v in PUBLISHED.items()]
    out = pd.DataFrame(rows)
    out.to_csv(cfg.path("tables") / "gse20271_publication_check.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
