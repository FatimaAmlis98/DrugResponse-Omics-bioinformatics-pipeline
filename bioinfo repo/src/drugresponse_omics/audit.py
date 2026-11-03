"""Phase 2 feasibility audit.

Loads the registered raw files (via the data manifest), harmonises identifiers and
computes the counts needed for the go/no-go decision: breast cell lines per drug with
both a response value and matched expression, cross-screen overlap, and clinical
cohort eligibility. Every number written by this module is computed from the files;
nothing is filled in by hand.
"""

from __future__ import annotations

import io
import logging
import math
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .harmonization import find_compound_records, map_cell_lines

logger = logging.getLogger(__name__)


# --------------------------------------------------------------------------- loaders
def load_gdsc_fitted(path: Path) -> pd.DataFrame:
    """Load a GDSC fitted dose-response table (xlsx or csv)."""
    path = Path(path)
    df = pd.read_excel(path) if path.suffix in {".xlsx", ".xls"} else pd.read_csv(path)
    required = {"COSMIC_ID", "CELL_LINE_NAME", "SANGER_MODEL_ID", "TCGA_DESC",
                "DRUG_ID", "DRUG_NAME", "LN_IC50", "AUC"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"GDSC fitted file {path} lacks columns {sorted(missing)}")
    return df


def load_depmap_expression(path: Path) -> pd.DataFrame:
    """Load a DepMap expression CSV as a (models x genes) frame indexed by ModelID.

    Handles both the older layout (first column = ModelID) and the newer layout with
    explicit ``ModelID`` and ``IsDefaultEntryForModel`` columns, in which case only the
    default entry per model is kept.
    """
    df = pd.read_csv(path)
    if "ModelID" in df.columns:
        if "IsDefaultEntryForModel" in df.columns:
            df = df[df["IsDefaultEntryForModel"].astype(str).str.lower().isin(["yes", "true"])]
        meta = [c for c in df.columns if not _looks_like_gene_column(c) and c != "ModelID"]
        df = df.drop(columns=meta).set_index("ModelID")
    else:
        df = df.set_index(df.columns[0])
    df.index.name = "ModelID"
    if df.index.duplicated().any():
        raise ValueError(f"Duplicate ModelIDs remain in expression file {path}")
    return df


def _looks_like_gene_column(col: str) -> bool:
    return "(" in col and col.endswith(")")


def load_ctrp_zip(path: Path) -> dict[str, pd.DataFrame]:
    """Read the four CTRP v2 tables needed for the audit from the expanded-dataset zip."""
    wanted = {
        "curves": "v20.data.curves_post_qc.txt",
        "experiment": "v20.meta.per_experiment.txt",
        "cell_line": "v20.meta.per_cell_line.txt",
        "compound": "v20.meta.per_compound.txt",
    }
    out: dict[str, pd.DataFrame] = {}
    with zipfile.ZipFile(path) as zf:
        names = zf.namelist()
        for key, fname in wanted.items():
            match = [n for n in names if n.endswith(fname)]
            if len(match) != 1:
                raise ValueError(f"Expected exactly one {fname} in {path}, found {match}")
            with zf.open(match[0]) as fh:
                out[key] = pd.read_csv(io.TextIOWrapper(fh, encoding="utf-8"), sep="\t")
    return out


def parse_geo_series_matrix(path: Path) -> tuple[dict[str, list[str]], pd.DataFrame]:
    """Parse a GEO series-matrix header into series metadata and a per-sample table.

    Repeated ``!Sample_characteristics_ch1`` rows of the form ``key: value`` become one
    column per key. The expression table itself is not loaded here.
    """
    import gzip

    opener = gzip.open if str(path).endswith(".gz") else open
    series: dict[str, list[str]] = {}
    sample_rows: dict[str, list[str]] = {}
    characteristics: list[list[str]] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            tag, values = parts[0], parts[1:]
            if tag.startswith("!Series_"):
                series.setdefault(tag[len("!Series_"):], []).extend(values)
            elif tag == "!Sample_characteristics_ch1":
                characteristics.append(values)
            elif tag.startswith("!Sample_"):
                sample_rows.setdefault(tag[len("!Sample_"):], values)
    samples = pd.DataFrame(sample_rows)
    for values in characteristics:
        for i, cell in enumerate(values):
            if ":" in cell:
                key, val = cell.split(":", 1)
                samples.loc[i, key.strip()] = val.strip()
    return series, samples


# --------------------------------------------------------------------------- statistics
def min_detectable_correlation(n: int, alpha: float = 0.05, power: float = 0.8) -> float:
    """Smallest |rho| detectable with a two-sided test (Fisher z approximation).

    Used only to describe statistical power in the feasibility report. Returns NaN for n<=3.
    """
    if n <= 3:
        return float("nan")
    z_needed = stats.norm.ppf(1 - alpha / 2) + stats.norm.ppf(power)
    return float(math.tanh(z_needed / math.sqrt(n - 3)))


# --------------------------------------------------------------------------- summaries
def summarise_response_table(
    df: pd.DataFrame, *, dataset: str, cell_col: str, drug_col: str, value_cols: list[str]
) -> dict[str, Any]:
    """Generic dataset-level summary for a long-format drug-response table."""
    dup = df.duplicated(subset=[cell_col, drug_col]).sum()
    missing = {f"missing_pct_{c}": round(100 * df[c].isna().mean(), 3) for c in value_cols}
    return {
        "dataset": dataset,
        "n_records": int(len(df)),
        "n_cell_lines": int(df[cell_col].nunique()),
        "n_drugs": int(df[drug_col].nunique()),
        "n_duplicate_cell_drug_pairs": int(dup),
        **missing,
    }


def drug_coverage(
    response: pd.DataFrame,
    *,
    dataset: str,
    drug_label: str,
    compound_ids: list[str],
    drug_col: str,
    cell_col: str,
    value_col: str,
    breast_cells: set[str],
    cells_with_expression: set[str],
    feasibility_min: int,
) -> dict[str, Any]:
    """Coverage of one drug in one screen, restricted to breast lines with expression."""
    sub = response[response[drug_col].astype(str).isin(compound_ids)]
    usable = sub[sub[value_col].notna()]
    breast = usable[usable[cell_col].isin(breast_cells)]
    matched = breast[breast[cell_col].isin(cells_with_expression)]
    n_matched = int(matched[cell_col].nunique())
    return {
        "dataset": dataset,
        "drug": drug_label,
        "compound_ids": ";".join(compound_ids),
        "response_metric": value_col,
        "n_records": int(len(sub)),
        "n_cell_lines_any_tissue": int(usable[cell_col].nunique()),
        "n_breast_cell_lines": int(breast[cell_col].nunique()),
        "n_breast_with_expression": n_matched,
        "n_breast_duplicate_records": int(breast.duplicated(subset=[cell_col]).sum()),
        "missing_response_pct": round(100 * sub[value_col].isna().mean(), 3) if len(sub) else
        float("nan"),
        "min_detectable_rho_alpha05": round(min_detectable_correlation(n_matched), 3),
        "meets_target": n_matched >= feasibility_min,
        "target": feasibility_min,
    }


@dataclass
class AuditOutputs:
    dataset_summary: pd.DataFrame
    drug_coverage: pd.DataFrame
    cell_line_overlap: pd.DataFrame
    cell_line_mapping: pd.DataFrame
    drug_mapping: pd.DataFrame
    clinical_summary: pd.DataFrame


def summarise_clinical_cohort(accession: str, series: dict[str, list[str]],
                              samples: pd.DataFrame) -> dict[str, Any]:
    """Describe a GEO cohort's eligibility-relevant fields without interpreting them."""
    cols = list(samples.columns)
    resp_cols = [c for c in cols if any(k in c.lower() for k in
                                        ("pcr", "pathologic", "response", "rcb"))]
    regimen_cols = [c for c in cols if any(k in c.lower() for k in
                                           ("treatment", "chemo", "regimen", "arm", "drug"))]
    er_cols = [c for c in cols if c.lower().startswith("er") or "esr1" in c.lower()]
    row: dict[str, Any] = {
        "accession": accession,
        "title": " ".join(series.get("title", []))[:200],
        "n_samples": int(len(samples)),
        "platforms": ";".join(sorted(set(samples.get("platform_id", pd.Series([""])).astype(str)))),
        "source_names": ";".join(sorted(set(samples.get("source_name_ch1",
                                                        pd.Series([""])).astype(str))))[:200],
        "response_fields": ";".join(resp_cols),
        "regimen_fields": ";".join(regimen_cols),
        "er_fields": ";".join(er_cols),
        "characteristic_fields": ";".join(c for c in cols if c not in
                                          {"geo_accession", "title", "platform_id"})[:500],
    }
    for c in resp_cols + regimen_cols:
        counts = samples[c].fillna("NA").value_counts().to_dict()
        row[f"values[{c}]"] = "; ".join(f"{k}={v}" for k, v in counts.items())[:500]
    return row


# --------------------------------------------------------------------------- orchestration
def run_audit(cfg: ProjectConfig, write: bool = True) -> AuditOutputs:
    """Run the full Phase 2 audit from manifest-registered files."""
    manifest = cfg.path("manifest")
    root = cfg.root
    filt = cfg.project["cancer_filters"][cfg.project["project"]["cancer_type"]]
    feas = cfg.project["feasibility"]

    gdsc = load_gdsc_fitted(require_in_manifest(manifest, "gdsc2", "fitted_dose_response", root))
    model = pd.read_csv(require_in_manifest(manifest, "depmap", "model_metadata", root))
    expr = load_depmap_expression(require_in_manifest(manifest, "depmap",
                                                      "expression_tpm_log1p", root))
    ctrp = load_ctrp_zip(require_in_manifest(manifest, "ctrp_v2", "expanded_dataset", root))
    gdsc_compounds = pd.read_csv(require_in_manifest(manifest, "gdsc2", "screened_compounds",
                                                     root))

    # --- cell-line mapping onto DepMap ModelID
    gdsc_lines = gdsc.drop_duplicates("SANGER_MODEL_ID")[
        ["SANGER_MODEL_ID", "COSMIC_ID", "CELL_LINE_NAME", "TCGA_DESC"]]
    ref_cols = {"id": "ModelID", "sanger": "SangerModelID", "cosmic": "COSMICID",
                "rrid": "RRID", "name": "StrippedCellLineName"}
    gmap = map_cell_lines(gdsc_lines, model, source_label="GDSC2", reference_cols=ref_cols,
                          source_cols={"id": "SANGER_MODEL_ID", "sanger": "SANGER_MODEL_ID",
                                       "cosmic": "COSMIC_ID", "name": "CELL_LINE_NAME"})
    ctrp_lines = ctrp["cell_line"]
    cmap = map_cell_lines(ctrp_lines, model, source_label="CTRPv2", reference_cols=ref_cols,
                          source_cols={"id": "master_ccl_id", "name": "ccl_name"})
    mapping = pd.concat([gmap, cmap], ignore_index=True)

    breast_models = set(model.loc[model["OncotreeLineage"].isin(
        filt["depmap_oncotree_lineage"]), "ModelID"].astype(str))
    expr_models = set(expr.index.astype(str))

    # --- attach ModelIDs to response tables
    g2m = dict(zip(gmap["source_id"], gmap["reference_id"], strict=True))
    gdsc = gdsc.assign(ModelID=gdsc["SANGER_MODEL_ID"].astype(str).map(g2m).fillna(""))
    gdsc_breast_src = set(gdsc.loc[gdsc["TCGA_DESC"].isin(filt["gdsc_tcga_desc"]), "ModelID"])
    c2m = dict(zip(cmap["source_id"], cmap["reference_id"], strict=True))
    exp = ctrp["experiment"].drop_duplicates("experiment_id")[["experiment_id", "master_ccl_id"]]
    curves = ctrp["curves"].merge(exp, on="experiment_id", how="left")
    curves["ModelID"] = curves["master_ccl_id"].astype(str).map(c2m).fillna("")
    ctrp_breast_ids = set(ctrp_lines.loc[ctrp_lines["ccle_primary_site"].isin(
        filt["ctrp_primary_site"]), "master_ccl_id"].astype(str))
    ctrp_breast = {c2m.get(i, "") for i in ctrp_breast_ids} - {""}

    # Breast = source annotation AND DepMap lineage agree; disagreements are reported.
    gdsc_breast = (gdsc_breast_src - {""}) & breast_models
    ctrp_breast_ok = ctrp_breast & breast_models

    # --- drug mapping
    drug_rows, coverage_rows, overlap_rows = [], [], []
    all_drugs = {**cfg.drugs["drugs"], **cfg.drugs.get("alternatives", {})}
    for label, spec in all_drugs.items():
        gd = find_compound_records(gdsc_compounds, spec["synonyms"], id_col="DRUG_ID",
                                   name_col="DRUG_NAME", synonym_col="SYNONYMS")
        gd_ids = [i for i in gd["compound_id"] if i in set(gdsc["DRUG_ID"].astype(str))]
        ct = find_compound_records(ctrp["compound"], spec["synonyms"], id_col="master_cpd_id",
                                   name_col="cpd_name")
        ct_ids = list(ct["compound_id"])
        for src, tab, used in (("GDSC2", gd, gd_ids), ("CTRPv2", ct, ct_ids)):
            for _, r in tab.iterrows():
                drug_rows.append({"drug": label, "dataset": src, **r.to_dict(),
                                  "present_in_response_table": r["compound_id"] in used})
        cov_g = drug_coverage(gdsc, dataset="GDSC2", drug_label=label, compound_ids=gd_ids,
                              drug_col="DRUG_ID", cell_col="ModelID", value_col="LN_IC50",
                              breast_cells=gdsc_breast, cells_with_expression=expr_models,
                              feasibility_min=feas["min_discovery_cell_lines_per_drug"])
        cov_c = drug_coverage(curves, dataset="CTRPv2", drug_label=label, compound_ids=ct_ids,
                              drug_col="master_cpd_id", cell_col="ModelID",
                              value_col="area_under_curve", breast_cells=ctrp_breast_ok,
                              cells_with_expression=expr_models,
                              feasibility_min=feas["min_replication_cell_lines_per_drug"])
        cov_g["role"] = "primary" if label in cfg.drugs["drugs"] else "alternative"
        cov_c["role"] = cov_g["role"]
        coverage_rows += [cov_g, cov_c]

        def _lines(df: pd.DataFrame, ids: list[str], col: str, value: str,
                   breast: set[str]) -> set[str]:
            s = df[df[col].astype(str).isin(ids) & df[value].notna()]
            return set(s["ModelID"]) & breast & expr_models

        g_set = _lines(gdsc, gd_ids, "DRUG_ID", "LN_IC50", gdsc_breast)
        c_set = _lines(curves, ct_ids, "master_cpd_id", "area_under_curve", ctrp_breast_ok)
        overlap_rows.append({"drug": label, "n_gdsc2_breast": len(g_set),
                             "n_ctrp_breast": len(c_set), "n_shared": len(g_set & c_set),
                             "n_ctrp_only": len(c_set - g_set),
                             "shared_model_ids": ";".join(sorted(g_set & c_set))})

    summary = pd.DataFrame([
        summarise_response_table(gdsc, dataset="GDSC2", cell_col="SANGER_MODEL_ID",
                                 drug_col="DRUG_ID", value_cols=["LN_IC50", "AUC"]),
        summarise_response_table(curves, dataset="CTRPv2", cell_col="master_ccl_id",
                                 drug_col="master_cpd_id", value_cols=["area_under_curve"]),
        {"dataset": "DepMap expression", "n_cell_lines": int(expr.shape[0]),
         "n_genes": int(expr.shape[1]),
         "missing_pct_expression": round(100 * float(np.isnan(expr.to_numpy(float)).mean()), 3),
         "n_breast_models_with_expression": len(breast_models & expr_models)},
    ])
    summary.loc[summary["dataset"] == "GDSC2", "n_breast_cell_lines"] = len(gdsc_breast)
    summary.loc[summary["dataset"] == "CTRPv2", "n_breast_cell_lines"] = len(ctrp_breast_ok)
    summary["breast_annotation_disagreements"] = [
        len((gdsc_breast_src - {""}) ^ ((gdsc_breast_src - {""}) & breast_models)),
        len(ctrp_breast ^ ctrp_breast_ok), np.nan]

    clinical = []
    for acc in ("gse25065", "gse20271"):
        try:
            p = require_in_manifest(manifest, acc, "series_matrix", root)
            series, samples = parse_geo_series_matrix(p)
            clinical.append(summarise_clinical_cohort(acc.upper(), series, samples))
        except FileNotFoundError as exc:
            clinical.append({"accession": acc.upper(), "status": f"not available: {exc}"})

    out = AuditOutputs(summary, pd.DataFrame(coverage_rows), pd.DataFrame(overlap_rows),
                       mapping, pd.DataFrame(drug_rows), pd.DataFrame(clinical))
    if write:
        tables = cfg.path("tables")
        tables.mkdir(parents=True, exist_ok=True)
        out.dataset_summary.to_csv(tables / "dataset_summary.csv", index=False)
        out.drug_coverage.to_csv(tables / "drug_coverage.csv", index=False)
        out.cell_line_overlap.to_csv(tables / "cell_line_overlap.csv", index=False)
        out.cell_line_mapping.to_csv(tables / "cell_line_mapping.csv", index=False)
        out.drug_mapping.to_csv(tables / "drug_mapping.csv", index=False)
        out.clinical_summary.to_csv(tables / "clinical_cohort_summary.csv", index=False)
        logger.info("Audit tables written to %s", tables)
    return out
