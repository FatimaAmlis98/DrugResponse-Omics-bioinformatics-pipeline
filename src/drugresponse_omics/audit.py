"""Phase 2 feasibility audit.

Sources (approved 2026-11-03; see docs/final_research_protocol.md §9):

* GDSC2 r8.5 fitted dose-response (discovery response)
* Cell Model Passports model list (identifier reference) and RNA-seq (expression)
* CTRP v2 raw replicate viability data (replication response)
* GEO series matrices GSE25065 / GSE20271 (clinical cohorts)

Every number written here is computed from manifest-registered files.
"""

from __future__ import annotations

import gzip
import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd
from scipy import stats

from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .expression import source_inventory, stream_cmp_rnaseq, to_matrix
from .harmonization import find_compound_records, map_names_tiered

logger = logging.getLogger(__name__)

CMP_NAME_TIERS = [("model_name", "exact"), ("CCLE_ID", "prefix"), ("synonyms", "list")]


# --------------------------------------------------------------------------- loaders
def load_gdsc_fitted(path: Path) -> pd.DataFrame:
    """Load a GDSC fitted dose-response table (xlsx or csv)."""
    path = Path(path)
    df = pd.read_excel(path) if path.suffix in {".xlsx", ".xls"} else pd.read_csv(path)
    required = {"COSMIC_ID", "CELL_LINE_NAME", "SANGER_MODEL_ID", "TCGA_DESC",
                "DRUG_ID", "DRUG_NAME", "LN_IC50", "AUC", "MIN_CONC", "MAX_CONC"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"GDSC fitted file {path} lacks columns {sorted(missing)}")
    return df


def load_ctrp_replicates(path: Path) -> pd.DataFrame:
    """Load CTRP raw replicates (cell_line, drug, replicate, dose, response)."""
    df = pd.read_csv(path, dtype={"cell_line": str, "drug": str})
    required = {"cell_line", "drug", "replicate", "dose", "response"}
    if required - set(df.columns):
        raise ValueError(f"CTRP replicate file {path} lacks {sorted(required - set(df.columns))}")
    return df


def parse_geo_series_matrix(path: Path) -> tuple[dict[str, list[str]], pd.DataFrame]:
    """Parse a GEO series-matrix header into series metadata and a per-sample table.

    Repeated ``!Sample_characteristics_ch1`` rows of the form ``key: value`` become one
    column per key. The expression table itself is not loaded here.
    """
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

    Describes statistical power in the feasibility report. Returns NaN for n<=3.
    """
    if n <= 3:
        return float("nan")
    z_needed = stats.norm.ppf(1 - alpha / 2) + stats.norm.ppf(power)
    return float(math.tanh(z_needed / math.sqrt(n - 3)))


def summarise_clinical_cohort(accession: str, series: dict[str, list[str]],
                              samples: pd.DataFrame) -> dict[str, Any]:
    """Describe a GEO cohort's eligibility-relevant fields without interpreting them."""
    cols = list(samples.columns)
    resp_cols = [c for c in cols if any(k in c.lower() for k in
                                        ("pcr", "pathologic", "response", "rcb"))]
    regimen_cols = [c for c in cols if any(k in c.lower() for k in
                                           ("treatment", "chemo", "regimen", "arm", "taxane",
                                            "randomi"))]
    er_cols = [c for c in cols if c.lower().startswith("er") or "esr1" in c.lower()]
    row: dict[str, Any] = {
        "accession": accession,
        "title": " ".join(series.get("title", []))[:200],
        "n_samples": int(len(samples)),
        "platforms": ";".join(sorted(set(samples.get("platform_id", pd.Series([""])).astype(str)))),
        "response_fields": ";".join(resp_cols),
        "regimen_fields": ";".join(regimen_cols),
        "er_fields": ";".join(er_cols),
    }
    for c in resp_cols + regimen_cols + er_cols:
        counts = samples[c].fillna("NA").value_counts()
        if len(counts) <= 15:
            row[f"values[{c}]"] = "; ".join(f"{k}={v}" for k, v in counts.items())
        else:
            row[f"values[{c}]"] = f"{len(counts)} distinct values"
    return row


# --------------------------------------------------------------------------- outputs
@dataclass
class AuditOutputs:
    dataset_summary: pd.DataFrame
    drug_coverage: pd.DataFrame
    cell_line_overlap: pd.DataFrame
    cell_line_mapping: pd.DataFrame
    drug_mapping: pd.DataFrame
    clinical_summary: pd.DataFrame
    expression_sources: pd.DataFrame


def _expression_long(cfg: ProjectConfig, model_ids: set[str]) -> pd.DataFrame:
    """Breast-model RNA-seq rows, cached in data/processed (re-derivable from raw)."""
    zip_path = require_in_manifest(cfg.path("manifest"), "cell_model_passports", "rnaseq_all",
                                   cfg.root)
    cache = cfg.path("processed") / "cmp_rnaseq_breast_long.csv.gz"
    stamp = cache.with_name(cache.name + ".request.txt")
    key = "\n".join([zip_path.name, *sorted(model_ids)])
    if cache.exists() and stamp.exists() and stamp.read_text() == key:
        return pd.read_csv(cache, dtype={"model_id": str})
    long = stream_cmp_rnaseq(zip_path, model_ids)
    cache.parent.mkdir(parents=True, exist_ok=True)
    long.to_csv(cache, index=False)
    stamp.write_text(key)
    return long


def run_audit(cfg: ProjectConfig, write: bool = True) -> AuditOutputs:
    """Run the Phase 2 audit from manifest-registered files."""
    man, root = cfg.path("manifest"), cfg.root
    filt = cfg.project["cancer_filters"][cfg.project["project"]["cancer_type"]]
    feas = cfg.project["feasibility"]
    min_doses = int(feas.get("min_ctrp_doses_per_curve", 8))
    priority = list(cfg.project.get("expression", {}).get("source_priority", ["Broad", "Sanger"]))

    gdsc = load_gdsc_fitted(require_in_manifest(man, "gdsc2", "fitted_dose_response", root))
    cpds = pd.read_csv(require_in_manifest(man, "gdsc2", "screened_compounds", root))
    models = pd.read_csv(require_in_manifest(man, "cell_model_passports", "model_list", root),
                         low_memory=False, dtype={"model_id": str})
    ctrp = load_ctrp_replicates(require_in_manifest(man, "ctrp_v2", "raw_replicates", root))

    # ---- reference tissue and expression
    cmp_breast = set(models.loc[models["tissue"].isin(filt["cmp_tissue"]), "model_id"])
    long = _expression_long(cfg, cmp_breast)
    expr, chosen = to_matrix(long, priority)
    expr_models = set(expr.index)
    sources = source_inventory(long).merge(chosen.rename("chosen_source").reset_index(),
                                           on="model_id", how="left")

    # ---- cell-line mapping
    gdsc_lines = gdsc.drop_duplicates("SANGER_MODEL_ID")
    gmap = pd.DataFrame({
        "source": "GDSC2", "source_id": gdsc_lines["SANGER_MODEL_ID"].astype(str),
        "source_name": gdsc_lines["CELL_LINE_NAME"].astype(str),
        "reference_id": gdsc_lines["SANGER_MODEL_ID"].astype(str).where(
            gdsc_lines["SANGER_MODEL_ID"].astype(str).isin(models["model_id"]), ""),
        "match_method": "sanger_model_id", "n_candidates": 1,
        "source_tissue": gdsc_lines["TCGA_DESC"].astype(str),
    })
    gmap.loc[gmap["reference_id"] == "", ["match_method", "n_candidates"]] = ["unmatched", 0]
    cmap = map_names_tiered(ctrp["cell_line"].unique(), models, id_col="model_id",
                            tiers=CMP_NAME_TIERS, source_label="CTRPv2")
    cmap["source_tissue"] = ""
    mapping = pd.concat([gmap, cmap], ignore_index=True)
    tissue = dict(zip(models["model_id"], models["tissue"], strict=True))
    mapping["reference_tissue"] = mapping["reference_id"].map(tissue).fillna("")
    mapping["has_expression"] = mapping["reference_id"].isin(expr_models)

    gdsc_breast = set(gdsc.loc[gdsc["TCGA_DESC"].isin(filt["gdsc_tcga_desc"]),
                               "SANGER_MODEL_ID"].astype(str)) & cmp_breast
    c2m = dict(zip(cmap["source_id"], cmap["reference_id"], strict=True))
    ctrp = ctrp.assign(model_id=ctrp["cell_line"].map(c2m).fillna(""))

    # ---- per-drug coverage
    cov_rows, drug_rows, overlap_rows = [], [], []
    for label, spec in cfg.drugs["drugs"].items():
        if str(spec.get("status", "")).startswith("excluded"):
            continue
        gids = [str(i) for i in spec.get("gdsc2_drug_ids", [])]
        g = gdsc[gdsc["DRUG_ID"].astype(str).isin(gids)]
        for _, r in find_compound_records(cpds, spec["synonyms"], id_col="DRUG_ID",
                                          name_col="DRUG_NAME", synonym_col="SYNONYMS").iterrows():
            drug_rows.append({"drug": label, "dataset": "GDSC2", **r.to_dict(),
                              "used": r["compound_id"] in gids,
                              "n_response_records": int((gdsc["DRUG_ID"].astype(str)
                                                         == r["compound_id"]).sum())})
        g_b = g[g["SANGER_MODEL_ID"].astype(str).isin(gdsc_breast) & g["LN_IC50"].notna()]
        g_set = set(g_b["SANGER_MODEL_ID"].astype(str)) & expr_models
        n_g = len(g_set)
        cov_rows.append({
            "dataset": "GDSC2", "drug": label, "compound": ";".join(g["DRUG_NAME"].unique()),
            "compound_ids": ";".join(gids), "relation": "same compound",
            "response_metrics": "LN_IC50; AUC",
            "n_cell_lines_any_tissue": int(g["SANGER_MODEL_ID"].nunique()),
            "n_breast_cell_lines": int(g_b["SANGER_MODEL_ID"].nunique()),
            "n_breast_with_expression": n_g,
            "n_breast_duplicate_records": int(g_b.duplicated("SANGER_MODEL_ID").sum()),
            "pct_breast_ln_ic50_above_max_conc": round(100 * float(
                (g_b["LN_IC50"] > g_b["MAX_CONC"].map(math.log)).mean()), 1) if len(g_b) else
            float("nan"),
            "conc_range_uM": f"{g['MIN_CONC'].min():.3g}-{g['MAX_CONC'].max():.3g}"
            if len(g) else "",
            "min_detectable_rho_alpha05": round(min_detectable_correlation(n_g), 3),
            "target": feas["min_discovery_cell_lines_per_drug"],
            "meets_target": n_g >= feas["min_discovery_cell_lines_per_drug"],
        })

        ctrp_names = spec.get("ctrp_compounds", [])
        relation = spec.get("ctrp_relation", "same compound")
        c = ctrp[ctrp["drug"].isin(ctrp_names)]
        for name in ctrp_names:
            drug_rows.append({"drug": label, "dataset": "CTRPv2", "compound_id": name,
                              "compound_name": name, "matched_on": relation,
                              "used": True,
                              "n_response_records": int((ctrp["drug"] == name).sum())})
        curves = (c[c["response"].notna()].groupby("model_id")
                  .agg(n_doses=("dose", "nunique"), dmin=("dose", "min"), dmax=("dose", "max")))
        curves = curves[curves.index != ""]
        usable = curves[curves["n_doses"] >= min_doses]
        c_b = set(usable.index) & cmp_breast
        c_set = c_b & expr_models
        n_c = len(c_set)
        cov_rows.append({
            "dataset": "CTRPv2", "drug": label, "compound": ";".join(ctrp_names),
            "compound_ids": ";".join(ctrp_names), "relation": relation,
            "response_metrics": "viability replicates (AUC computed downstream)",
            "n_cell_lines_any_tissue": int(len(usable)),
            "n_breast_cell_lines": len(c_b), "n_breast_with_expression": n_c,
            "n_breast_curves_below_min_doses": int(len(set(curves.index) & cmp_breast) - len(c_b)),
            "conc_range_uM": f"{10 ** c['dose'].min():.3g}-{10 ** c['dose'].max():.3g}"
            if len(c) else "",
            "min_detectable_rho_alpha05": round(min_detectable_correlation(n_c), 3),
            "target": feas["min_replication_cell_lines_per_drug"],
            "meets_target": n_c >= feas["min_replication_cell_lines_per_drug"],
        })
        overlap_rows.append({
            "drug": label, "ctrp_compound": ";".join(ctrp_names), "relation": relation,
            "n_gdsc2_breast_with_expr": n_g, "n_ctrp_breast_with_expr": n_c,
            "n_shared": len(g_set & c_set), "n_ctrp_only": len(c_set - g_set),
            "n_gdsc2_only": len(g_set - c_set),
            "shared_model_ids": ";".join(sorted(g_set & c_set)),
            "ctrp_only_model_ids": ";".join(sorted(c_set - g_set)),
        })

    # ---- dataset summary
    ctrp_breast_all = set(ctrp["model_id"]) & cmp_breast
    summary = pd.DataFrame([
        {"dataset": "GDSC2 r8.5 fitted", "n_records": len(gdsc),
         "n_cell_lines": gdsc["SANGER_MODEL_ID"].nunique(), "n_drug_ids": gdsc["DRUG_ID"].nunique(),
         "n_breast_cell_lines": len(gdsc_breast),
         "n_duplicate_line_drug_pairs": int(gdsc.duplicated(["SANGER_MODEL_ID", "DRUG_ID"]).sum()),
         "missing_pct_LN_IC50": round(100 * gdsc["LN_IC50"].isna().mean(), 3),
         "missing_pct_AUC": round(100 * gdsc["AUC"].isna().mean(), 3)},
        {"dataset": "CTRPv2 raw replicates", "n_records": len(ctrp),
         "n_cell_lines": ctrp["cell_line"].nunique(), "n_drug_ids": ctrp["drug"].nunique(),
         "n_breast_cell_lines": len(ctrp_breast_all),
         "n_unmapped_cell_lines": int((cmap["reference_id"] == "").sum()),
         "missing_pct_response": round(100 * ctrp["response"].isna().mean(), 3)},
        {"dataset": "CMP RNA-seq (breast models)", "n_cell_lines": len(expr_models),
         "n_genes": expr.shape[1],
         "missing_pct_expression": round(100 * float(expr.isna().to_numpy().mean()), 3),
         "n_breast_cell_lines": len(expr_models & cmp_breast),
         "notes": "chosen source per model: " + "; ".join(
             f"{k}={v}" for k, v in chosen.value_counts().items())},
    ])

    clinical = []
    for acc in ("gse25065", "gse20271"):
        try:
            series, samples = parse_geo_series_matrix(
                require_in_manifest(man, acc, "series_matrix", root))
            clinical.append(summarise_clinical_cohort(acc.upper(), series, samples))
        except FileNotFoundError as exc:
            clinical.append({"accession": acc.upper(), "status": f"not available: {exc}"})

    out = AuditOutputs(summary, pd.DataFrame(cov_rows), pd.DataFrame(overlap_rows), mapping,
                       pd.DataFrame(drug_rows), pd.DataFrame(clinical), sources)
    if write:
        tables = cfg.path("tables")
        tables.mkdir(parents=True, exist_ok=True)
        out.dataset_summary.to_csv(tables / "dataset_summary.csv", index=False)
        out.drug_coverage.to_csv(tables / "drug_coverage.csv", index=False)
        out.cell_line_overlap.to_csv(tables / "cell_line_overlap.csv", index=False)
        out.cell_line_mapping.to_csv(tables / "cell_line_mapping.csv", index=False)
        out.drug_mapping.to_csv(tables / "drug_mapping.csv", index=False)
        out.clinical_summary.to_csv(tables / "clinical_cohort_summary.csv", index=False)
        out.expression_sources.to_csv(tables / "expression_sources.csv", index=False)
        logger.info("Audit tables written to %s", tables)
    return out
