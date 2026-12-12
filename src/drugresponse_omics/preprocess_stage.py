"""Phase 3 stage: build analysis-ready, harmonised inputs and QC outputs.

Outputs (data/processed/, git-ignored, re-creatable):
  expression_breast_log2tpm.csv.gz   models x Ensembl genes (filtered)
  gene_annotation.csv                Ensembl -> HGNC symbol for retained genes
  response_gdsc2.csv                 LN_IC50 / AUC per model and study drug
  response_ctrp.csv                  CTRP AUC (full and GDSC2-shared range) per model
  gpl96_probe_map.csv                probe -> gene symbol (no GEO expression read)
Outputs (results/):
  tables/preprocessing_summary.csv, tables/expression_qc.csv, tables/response_qc.csv,
  tables/metric_concordance.csv, figures/expression_distribution.{png,pdf},
  figures/drug_response_distribution.{png,pdf}
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd

from .audit import CMP_NAME_TIERS, _expression_long, load_ctrp_replicates, load_gdsc_fitted
from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .expression import to_matrix
from .harmonization import map_names_tiered
from .preprocessing import (
    ctrp_auc,
    filter_expression_genes,
    gdsc_response,
    gene_annotation,
    gpl_probe_map,
    shared_log10_range,
)
from .quality_control import expression_sample_qc, metric_concordance, response_qc
from .visualization import PALETTE, save_figure, set_style

logger = logging.getLogger(__name__)


def run_preprocess(cfg: ProjectConfig) -> dict[str, Any]:
    man, root = cfg.path("manifest"), cfg.root
    proc, tables, figs = cfg.path("processed"), cfg.path("tables"), cfg.path("figures")
    for d in (proc, tables, figs):
        d.mkdir(parents=True, exist_ok=True)
    filt = cfg.project["cancer_filters"][cfg.project["project"]["cancer_type"]]
    priority = list(cfg.project["expression"]["source_priority"])
    min_doses = int(cfg.project["feasibility"]["min_ctrp_doses_per_curve"])
    summary: list[dict[str, Any]] = []

    def log(step: str, value: Any, note: str = "") -> None:
        summary.append({"step": step, "value": value, "note": note})

    # ---- expression
    models = pd.read_csv(require_in_manifest(man, "cell_model_passports", "model_list", root),
                         low_memory=False, dtype={"model_id": str})
    breast = set(models.loc[models["tissue"].isin(filt["cmp_tissue"]), "model_id"])
    long = _expression_long(cfg, breast)
    raw_expr, chosen = to_matrix(long, priority)
    ann = gene_annotation(pd.read_csv(require_in_manifest(
        man, "cell_model_passports", "gene_identifiers", root)))
    expr, steps = filter_expression_genes(raw_expr, ann)
    log("breast_models_in_cmp", len(breast))
    log("breast_models_with_rnaseq", raw_expr.shape[0],
        "; ".join(f"{k}={v}" for k, v in chosen.value_counts().items()))
    for k, v in steps.items():
        log(f"expression_{k}", v)
    max_val = float(np.nanmax(expr.to_numpy()))
    unlog_sum = float((np.power(2.0, raw_expr) - 1).sum(axis=1).median())
    log("expression_scale_check_median_tpm_sum", round(unlog_sum),
        "median per-model sum of 2^x-1 over ALL genes; ~1e6 confirms log2(TPM+1)")
    log("expression_scale_check_max_log2tpm", round(max_val, 2), "retained genes")
    if not 0.95e6 < unlog_sum < 1.05e6:
        raise ValueError(f"Expression scale check failed: TPM sum {unlog_sum:.0f}")
    expr.to_csv(proc / "expression_breast_log2tpm.csv.gz")
    ann.loc[expr.columns].to_csv(proc / "gene_annotation.csv")
    eqc = expression_sample_qc(expr)
    eqc.insert(0, "model_name", eqc.index.map(models.set_index("model_id")["model_name"]))
    eqc.insert(1, "expression_source", eqc.index.map(chosen))
    eqc.to_csv(tables / "expression_qc.csv")
    log("expression_models_qc_flagged", int(eqc["qc_flag"].sum()),
        ";".join(eqc.index[eqc["qc_flag"]]))

    # ---- responses
    gdsc = load_gdsc_fitted(require_in_manifest(man, "gdsc2", "fitted_dose_response", root))
    reps = load_ctrp_replicates(require_in_manifest(man, "ctrp_v2", "raw_replicates", root))
    cmap = map_names_tiered(reps["cell_line"].unique(), models, id_col="model_id",
                            tiers=CMP_NAME_TIERS, source_label="CTRPv2")
    c2m = dict(zip(cmap["source_id"], cmap["reference_id"], strict=True))
    gdsc_breast = set(gdsc.loc[gdsc["TCGA_DESC"].isin(filt["gdsc_tcga_desc"]),
                               "SANGER_MODEL_ID"].astype(str)) & set(expr.index)
    ctrp_models = breast & set(expr.index)

    g_all, c_all, rqc, conc = [], [], [], []
    for label, spec in cfg.drugs["drugs"].items():
        if str(spec.get("status", "")).startswith("excluded"):
            continue
        g = gdsc_response(gdsc, [str(i) for i in spec["gdsc2_drug_ids"]], gdsc_breast)
        g.insert(0, "drug", label)
        g_all.append(g)
        log(f"{label}_gdsc2_models", len(g))
        log(f"{label}_gdsc2_ic50_above_max_conc", int(g["ic50_above_max_conc"].sum()))
        for metric in ("ln_ic50", "auc"):
            q = response_qc(g.set_index("model_id")[metric])
            q = q.assign(drug=label, dataset="GDSC2", metric=metric)
            rqc.append(q.reset_index())
        conc.append({"drug": label, "comparison": "GDSC2 LN_IC50 vs GDSC2 AUC",
                     **metric_concordance(g.set_index("model_id")["ln_ic50"],
                                          g.set_index("model_id")["auc"])})
        for compound in spec.get("ctrp_compounds", []):
            rng = shared_log10_range(g, reps, compound)
            c = ctrp_auc(reps, compound, c2m, ctrp_models, rng, min_doses)
            c.insert(0, "drug", label)
            c["relation"] = spec.get("ctrp_relation", "")
            c["shared_range_log10_uM"] = f"{rng[0]:.2f}..{rng[1]:.2f}" if rng else ""
            c_all.append(c)
            log(f"{label}_ctrp_models", int(c["auc_full"].notna().sum()), compound)
            log(f"{label}_ctrp_shared_range_log10_uM",
                f"{rng[0]:.2f}..{rng[1]:.2f}" if rng else "none",
                f"median CTRP doses in range: {c['n_doses_in_shared_range'].median():.0f}")
            log(f"{label}_ctrp_median_replicate_spearman",
                round(float(c["replicate_spearman"].median()), 3))
            for metric in ("auc_full", "auc_shared_range"):
                q = response_qc(c.set_index("model_id")[metric])
                rqc.append(q.assign(drug=label, dataset="CTRPv2", metric=metric).reset_index())
            conc.append({"drug": label, "comparison": "CTRP AUC full vs shared range",
                         **metric_concordance(c.set_index("model_id")["auc_full"],
                                              c.set_index("model_id")["auc_shared_range"])})

    gresp = pd.concat(g_all, ignore_index=True)
    cresp = pd.concat(c_all, ignore_index=True)
    gresp.to_csv(proc / "response_gdsc2.csv", index=False)
    cresp.to_csv(proc / "response_ctrp.csv", index=False)
    rqc_df = pd.concat(rqc, ignore_index=True)
    # GDSC terms do not clearly allow redistributing per-line response values, so the
    # committed table keeps only the robust z-scores and outlier flags for GDSC2 rows.
    # The full values stay in data/processed/response_gdsc2.csv, which is not committed.
    rqc_df.loc[rqc_df["dataset"] == "GDSC2", "value"] = float("nan")
    rqc_df.to_csv(tables / "response_qc.csv", index=False)
    pd.DataFrame(conc).to_csv(tables / "metric_concordance.csv", index=False)

    # ---- GEO probe map only (no GEO expression read before signature lock)
    pm = gpl_probe_map(require_in_manifest(man, "gpl96", "annotation", root))
    pm.to_csv(proc / "gpl96_probe_map.csv", index=False)
    log("gpl96_probes", len(pm))
    log("gpl96_probes_single_gene", int(pm["usable"].sum()))
    log("gpl96_genes_overlap_with_rnaseq",
        int(pm.loc[pm["usable"], "gene_symbol"].isin(set(ann.loc[expr.columns,
                                                                 "hgnc_symbol"])).sum()),
        "probes whose symbol is among retained RNA-seq genes")

    summ = pd.DataFrame(summary)
    summ.to_csv(tables / "preprocessing_summary.csv", index=False)
    _figures(expr, eqc, gresp, cresp, figs)
    return {"summary": summ, "expression": expr, "gdsc": gresp, "ctrp": cresp}


def _figures(expr: pd.DataFrame, eqc: pd.DataFrame, gresp: pd.DataFrame,
             cresp: pd.DataFrame, figs) -> None:
    import matplotlib.pyplot as plt

    set_style()
    # Expression distribution
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.0), gridspec_kw={"width_ratios": [2, 1],
                                                                     "wspace": 0.35})
    order = expr.median(axis=1).sort_values().index
    axes[0].boxplot([expr.loc[m].to_numpy() for m in order], showfliers=False, widths=0.6,
                    medianprops={"color": PALETTE[5], "linestyle": "-", "linewidth": 1.2})
    axes[0].set_xticks([])
    axes[0].set_xlabel(f"Breast cancer cell lines (n = {expr.shape[0]}), ordered by median")
    axes[0].set_ylabel("log2(TPM + 1)")
    axes[0].set_title(f"A. Per-model expression ({expr.shape[1]:,} genes)")
    for src, col in (("Broad", PALETTE[0]), ("Sanger", PALETTE[1])):
        sel = eqc["expression_source"] == src
        axes[1].scatter(eqc.loc[sel, "median_spearman_to_others"],
                        eqc.loc[sel, "n_genes_detected"], s=14, color=col,
                        label=f"{src} (n={int(sel.sum())})")
    fl = eqc["qc_flag"]
    axes[1].scatter(eqc.loc[fl, "median_spearman_to_others"], eqc.loc[fl, "n_genes_detected"],
                    s=40, facecolors="none", edgecolors="k", label=f"QC flag (n={int(fl.sum())})")
    axes[1].set_xlabel("Median Spearman ρ to other models")
    axes[1].set_ylabel("Genes with log2(TPM+1) ≥ 1")
    axes[1].set_title("B. Sample QC")
    axes[1].legend(frameon=False, loc="lower right", fontsize=7)
    fig.tight_layout()
    save_figure(fig, figs, "expression_distribution",
                "Cell Model Passports rnaseq_all_20250117 (breast models, filtered genes)")

    # Drug-response distribution
    drugs = list(gresp["drug"].unique())
    fig, axes = plt.subplots(len(drugs), 3, figsize=(7.2, 2.3 * len(drugs)), squeeze=False)
    for i, d in enumerate(drugs):
        g = gresp[gresp["drug"] == d]
        c = cresp[cresp["drug"] == d]
        ax = axes[i, 0]
        ax.hist(g["ln_ic50"], bins=15, color=PALETTE[0], alpha=0.85)
        ax.axvline(np.log(g["max_conc_uM"].mode()[0]), color=PALETTE[5], ls="--", lw=1,
                   label="ln(max tested conc.)")
        ax.set_xlabel("GDSC2 LN_IC50 (ln µM)")
        ax.set_ylabel(f"{d.capitalize()}\nCell lines")
        ax.set_title(f"GDSC2 LN_IC50 (n={len(g)})")
        ax.legend(frameon=False, fontsize=7, loc="upper left")
        axes[i, 1].hist(g["auc"], bins=15, color=PALETTE[2], alpha=0.85)
        axes[i, 1].set_xlabel("GDSC2 AUC (fraction)")
        axes[i, 1].set_title(f"GDSC2 AUC (n={len(g)})")
        comp = c["compound"].iloc[0] if len(c) else ""
        axes[i, 2].hist(c["auc_full"].dropna(), bins=15, color=PALETTE[1], alpha=0.85,
                        label="full range")
        axes[i, 2].hist(c["auc_shared_range"].dropna(), bins=15, color=PALETTE[3], alpha=0.6,
                        label="GDSC2-shared range")
        axes[i, 2].set_xlabel("CTRP AUC (mean viability)")
        axes[i, 2].set_title(f"CTRP {comp} (n={int(c['auc_full'].notna().sum())})")
        axes[i, 2].legend(frameon=False, fontsize=7)
    fig.suptitle("Drug-response distributions in breast cancer cell lines "
                 "(higher = more resistant)", y=1.01)
    fig.tight_layout()
    save_figure(fig, figs, "drug_response_distribution",
                "GDSC2 r8.5 fitted; CTRP v2 raw replicates (Zenodo 17981848), AUC computed here")
