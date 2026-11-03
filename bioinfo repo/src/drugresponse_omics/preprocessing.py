"""Phase 3 preprocessing: gene annotation, expression matrix, response tables.

Pre-registered rules implemented here (docs/final_research_protocol.md):

* Expression: log2(TPM + 1) from Cell Model Passports RNA-seq, one sequencing source per
  model (Broad > Sanger). Genes kept if they have an HGNC symbol, a protein-coding proxy
  (RefSeq ``NM_`` accession, because the CMP gene table carries no biotype) and a
  non-missing value in every included model. Abundance/variance filters are NOT applied
  here: they are fitted on discovery lines in Phase 4.
* GDSC2 response: LN_IC50 and AUC (co-primary) per (model, drug); a flag marks LN_IC50
  values above ln(max tested concentration).
* CTRP response: replicate viabilities averaged per dose, then a normalised trapezoidal
  AUC over log10 dose (mean viability across the range; higher = more resistant, the
  same direction as GDSC2 AUC and LN_IC50). Computed over (a) the full CTRP range and
  (b) the range shared with the GDSC2 screen for that drug, if >= 3 CTRP doses fall in it.
* GEO: only the GPL96 probe -> gene map is built here. GEO expression values are not read
  until the Phase 8 signature lock.
"""

from __future__ import annotations

import gzip
import io
import logging
import math
from pathlib import Path

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


# --------------------------------------------------------------------------- genes
def gene_annotation(gene_ids: pd.DataFrame) -> pd.DataFrame:
    """Ensembl-indexed annotation with HGNC symbol and a protein-coding proxy flag."""
    ann = gene_ids.dropna(subset=["ensembl_gene_id"]).copy()
    ann = ann.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    ann["protein_coding_proxy"] = ann["refseq_id"].astype(str).str.startswith("NM_")
    return ann[["hgnc_symbol", "hgnc_id", "entrez_id", "refseq_id", "protein_coding_proxy"]]


def filter_expression_genes(expr: pd.DataFrame, ann: pd.DataFrame) -> tuple[pd.DataFrame,
                                                                           dict[str, int]]:
    """Apply the identifier / protein-coding / completeness filters, logging each step."""
    steps: dict[str, int] = {"genes_input": expr.shape[1]}
    keep = expr.columns[expr.columns.isin(ann.index)]
    steps["with_cmp_annotation"] = len(keep)
    sym = ann.loc[keep, "hgnc_symbol"]
    keep = sym[sym.notna()].index
    steps["with_hgnc_symbol"] = len(keep)
    keep = keep[ann.loc[keep, "protein_coding_proxy"].to_numpy()]
    steps["protein_coding_proxy"] = len(keep)
    sub = expr[keep]
    sub = sub.loc[:, sub.notna().all(axis=0)]
    steps["complete_in_all_models"] = sub.shape[1]
    # Duplicate HGNC symbols: keep the Ensembl gene with the highest mean expression.
    symbols = ann.loc[sub.columns, "hgnc_symbol"]
    order = sub.mean().sort_values(ascending=False).index
    first = symbols.loc[order][~symbols.loc[order].duplicated()].index
    sub = sub[sorted(first)]
    steps["unique_symbols"] = sub.shape[1]
    return sub, steps


# --------------------------------------------------------------------------- GDSC2
def gdsc_response(gdsc: pd.DataFrame, drug_ids: list[str], models: set[str]) -> pd.DataFrame:
    """Long table of GDSC2 responses for the given drug IDs and models."""
    sub = gdsc[gdsc["DRUG_ID"].astype(str).isin(drug_ids)
               & gdsc["SANGER_MODEL_ID"].astype(str).isin(models)].copy()
    out = pd.DataFrame({
        "model_id": sub["SANGER_MODEL_ID"].astype(str),
        "cell_line_name": sub["CELL_LINE_NAME"],
        "drug_id": sub["DRUG_ID"].astype(str),
        "ln_ic50": sub["LN_IC50"],
        "auc": sub["AUC"],
        "rmse": sub["RMSE"] if "RMSE" in sub else np.nan,
        "min_conc_uM": sub["MIN_CONC"], "max_conc_uM": sub["MAX_CONC"],
        "ic50_above_max_conc": sub["LN_IC50"] > np.log(sub["MAX_CONC"]),
    })
    if out.duplicated(["model_id", "drug_id"]).any():
        raise ValueError("Duplicate GDSC2 (model, drug) records; resolve before analysis")
    return out.reset_index(drop=True)


# --------------------------------------------------------------------------- CTRP
def normalised_auc(log_dose: np.ndarray, viability: np.ndarray,
                   lo: float | None = None, hi: float | None = None,
                   min_points: int = 3) -> float:
    """Trapezoidal AUC of viability over log10 dose, divided by the dose-range width.

    With ``lo``/``hi`` the curve is restricted to doses within [lo, hi]. Returns NaN if
    fewer than ``min_points`` doses remain. The result is a mean viability (1 = no effect).
    """
    order = np.argsort(log_dose)
    x, y = np.asarray(log_dose, float)[order], np.asarray(viability, float)[order]
    mask = np.isfinite(x) & np.isfinite(y)
    if lo is not None:
        mask &= x >= lo - 1e-9
    if hi is not None:
        mask &= x <= hi + 1e-9
    x, y = x[mask], y[mask]
    if len(x) < min_points or x[-1] - x[0] <= 0:
        return float("nan")
    return float(np.trapezoid(y, x) / (x[-1] - x[0]))


def ctrp_auc(replicates: pd.DataFrame, compound: str, cell_to_model: dict[str, str],
             models: set[str], shared_range: tuple[float, float] | None,
             min_doses: int = 8) -> pd.DataFrame:
    """Per-model CTRP AUC (full range and GDSC2-shared range) for one compound."""
    sub = replicates[replicates["drug"] == compound].copy()
    sub["model_id"] = sub["cell_line"].map(cell_to_model)
    sub = sub[sub["model_id"].isin(models)]
    rows = []
    for (model, line), g in sub.groupby(["model_id", "cell_line"]):
        per_dose = g.groupby("dose")["response"].mean()
        reps = g.pivot_table(index="dose", columns="replicate", values="response")
        rep_r = (reps.corr(method="spearman").iloc[0, 1]
                 if reps.shape[1] >= 2 and reps.dropna().shape[0] >= 3 else np.nan)
        x, y = per_dose.index.to_numpy(float), per_dose.to_numpy(float)
        rows.append({
            "model_id": model, "ctrp_cell_line": line, "compound": compound,
            "n_doses": len(per_dose), "n_replicates": g["replicate"].nunique(),
            "log10_dose_min": x.min(), "log10_dose_max": x.max(),
            "auc_full": normalised_auc(x, y) if len(x) >= min_doses else np.nan,
            "auc_shared_range": normalised_auc(x, y, *shared_range) if shared_range else np.nan,
            "n_doses_in_shared_range": int(((x >= shared_range[0] - 1e-9)
                                            & (x <= shared_range[1] + 1e-9)).sum())
            if shared_range else 0,
            "replicate_spearman": rep_r,
            "pct_viability_above_1_2": round(100 * float((g["response"] > 1.2).mean()), 2),
        })
    out = pd.DataFrame(rows)
    if out["model_id"].duplicated().any():
        dups = out.loc[out["model_id"].duplicated(keep=False), "ctrp_cell_line"].tolist()
        raise ValueError(f"Several CTRP cell lines map to one model: {dups}")
    return out


def shared_log10_range(gdsc_resp: pd.DataFrame, ctrp_reps: pd.DataFrame,
                       compound: str) -> tuple[float, float] | None:
    """Log10-uM dose interval covered by both the GDSC2 modal range and CTRP."""
    modal = gdsc_resp.groupby(["min_conc_uM", "max_conc_uM"]).size().idxmax()
    g_lo, g_hi = math.log10(modal[0]), math.log10(modal[1])
    d = ctrp_reps.loc[ctrp_reps["drug"] == compound, "dose"]
    lo, hi = max(g_lo, d.min()), min(g_hi, d.max())
    return (lo, hi) if hi > lo else None


# --------------------------------------------------------------------------- GEO
def gpl_probe_map(annot_path: Path) -> pd.DataFrame:
    """Probe -> gene symbol map from a GEO ``.annot.gz`` file.

    Probes annotated to several genes ('///') or to none are kept in the table but
    flagged ``usable = False``; they are excluded from signature scoring.
    """
    with gzip.open(annot_path, "rt", errors="replace") as fh:
        text = fh.read()
    start = text.index("\nID\t") + 1
    end = text.find("!platform_table_end")
    tab = pd.read_csv(io.StringIO(text[start:end if end > 0 else None]), sep="\t",
                      dtype=str, usecols=["ID", "Gene symbol", "Gene ID"])
    tab = tab.rename(columns={"ID": "probe_id", "Gene symbol": "gene_symbol",
                              "Gene ID": "entrez_id"})
    multi = tab["gene_symbol"].fillna("").str.contains("///")
    tab["usable"] = tab["gene_symbol"].notna() & ~multi
    return tab
