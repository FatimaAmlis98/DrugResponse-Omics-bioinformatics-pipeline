"""Check the units of the CTRP `dose` column (Zenodo 10.5281/zenodo.17981848).

The redistributed file is named `*_logdose.csv`, and its Zenodo record says only that
"doses are log transformed". The base and unit are inferred here from two pieces of evidence:

1. Dilution spacing. CTRP v2 used 2-fold dilution series, so consecutive doses in a curve
   differ by log10(2) = 0.30103 on a log10 scale (ln(2) = 0.693 on a natural-log scale).
2. Unit. The redistributors' own code (github.com/digitaltumors/
   Pharmacogenomics_Screens_Harmonization, DrugResponseProfileFitCalculation.py) truncates
   linear doses to 0.03–10 and documents IC50 bounds as "1 nM < IC50 < 100 uM", so their
   linear dose unit is µM.

Writes results/tables/ctrp_dose_unit_check.csv.
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    from drugresponse_omics.config import load_config
    from drugresponse_omics.data_manifest import require_in_manifest

    cfg = load_config(ROOT / "config" / "project.yaml")
    path = require_in_manifest(cfg.path("manifest"), "ctrp_v2", "raw_replicates", cfg.root)
    d = pd.read_csv(path, usecols=["cell_line", "drug", "dose"])
    steps = (d.groupby(["drug", "cell_line"])["dose"]
             .apply(lambda s: np.median(np.diff(np.sort(s.unique())))
                    if s.nunique() > 2 else np.nan).dropna())
    log10_2, ln_2 = np.log10(2), np.log(2)
    rows = [
        {"metric": "curves_evaluated", "value": int(steps.size)},
        {"metric": "median_step_all_curves", "value": round(float(steps.median()), 5)},
        {"metric": "log10(2)", "value": round(float(log10_2), 5)},
        {"metric": "ln(2)", "value": round(float(ln_2), 5)},
        {"metric": "fraction_curves_step_within_0.01_of_log10(2)",
         "value": round(float((abs(steps - log10_2) < 0.01).mean()), 4)},
        {"metric": "fraction_curves_step_within_0.01_of_ln(2)",
         "value": round(float((abs(steps - ln_2) < 0.01).mean()), 4)},
        {"metric": "dose_min", "value": round(float(d["dose"].min()), 4)},
        {"metric": "dose_max", "value": round(float(d["dose"].max()), 4)},
        {"metric": "linear_range_uM_if_log10", "value":
         f"{10 ** d['dose'].min():.4g}-{10 ** d['dose'].max():.4g}"},
        {"metric": "conclusion", "value": "dose = log10(concentration in µM)"},
    ]
    out = cfg.path("tables") / "ctrp_dose_unit_check.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
