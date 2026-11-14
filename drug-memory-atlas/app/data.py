"""Read-only access to pipeline outputs for the Streamlit app.

The app never recomputes scientific results: every number shown comes from a file written by
the reproducible pipeline under reports/. Missing files are reported, never filled in.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
RES = REPORTS / "statistical_results"
COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]  # validated categorical slots 1-3 (fixed order)
MUTED = "#898781"


@st.cache_data
def read_csv(rel: str) -> pd.DataFrame | None:
    p = REPORTS / rel
    if not p.exists():
        return None
    return pd.read_csv(p)


@st.cache_data
def read_json(rel: str) -> dict | None:
    p = REPORTS / rel
    return json.loads(p.read_text()) if p.exists() else None


def require(df: pd.DataFrame | None, rel: str) -> pd.DataFrame:
    """Stop the page with an explanation if a result file is missing."""
    if df is None:
        st.warning(
            f"Result file `reports/{rel}` is not present. Run the pipeline step that writes it "
            "(see README); the app does not display values that the pipeline has not produced."
        )
        st.stop()
    return df


def download(df: pd.DataFrame, name: str) -> None:
    st.download_button(f"Download {name} (CSV)", df.to_csv(index=False).encode(), file_name=name, mime="text/csv")


def nice_drug(s: str) -> str:
    return str(s).replace("AZD", "capivasertib").replace("KU", "KU-0063794").replace("MK", "MK-2206")


def persistence_table() -> pd.DataFrame | None:
    """Projection estimates from all studies that have an on-drug and a post-withdrawal sample."""
    rows = []
    r = read_csv("statistical_results/GSE145356/reversibility_summary.csv")
    sens = read_csv("statistical_results/GSE145356/sensitivity.csv")
    if r is not None:
        p = r.set_index("metric").loc["projection"]
        neg = None
        if sens is not None:
            m = sens.setting.str.startswith("negative control")
            neg = float(sens.loc[m, "projection"].iloc[0]) if m.any() else None
        rows.append(
            dict(
                study="GSE145356",
                model="CRC PDX (bulk, n=3 tumours)",
                treatment="CPT-11 (irinotecan)",
                projection=p.estimate,
                low=p.ci_low,
                high=p.ci_high,
                negative_control=neg,
                interval="tumour-level bootstrap",
                max_evidence="E3",
            )
        )
    for sub, model in [
        ("", "CRC organoid MSS, Exp 1 (2-week holiday)"),
        ("MSS_batch2/", "CRC organoid MSS, Exp 2 (3 weeks drug-free)"),
        ("MSI/", "CRC organoid MSI, Exp 2 (3 weeks drug-free)"),
    ]:
        t = read_csv(f"statistical_results/Oliveira2025/{sub}persistence_by_drug.csv")
        if t is None:
            continue
        for _, x in t.iterrows():
            rows.append(
                dict(
                    study="Oliveira 2025",
                    model=model,
                    treatment=nice_drug(x.drug),
                    projection=x.projection,
                    low=x.projection_ci_low,
                    high=x.projection_ci_high,
                    negative_control=x.negative_control_projection,
                    interval="clone-cluster bootstrap (not replication)",
                    max_evidence="E2",
                )
            )
    return pd.DataFrame(rows) if rows else None
