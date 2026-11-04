"""Phase 4: primary biomarker discovery in GDSC2 breast cancer cell lines.

Reads ONLY discovery data (GDSC2 responses, CMP expression, subtype labels). CTRP and GEO
are never touched here. Rules are those pre-registered in docs/final_research_protocol.md
(§3.1–3.4 and the 2026-11-03 amendments):

* Gene filter, fitted on discovery lines: log2(TPM+1) >= 1 in >= 20 % of lines, then the
  5,000 most variable of those genes.
* Spearman ρ vs LN_IC50 and vs AUC (co-primary), BH-FDR per drug × metric.
* Discovery hit: FDR < 0.10 for either metric and same sign for both.
* Score = mean(ρ_LN_IC50, ρ_AUC); signature = top 50 same-sign genes by |score| among hits
  (or among all same-sign genes if fewer than 50 hits). Locked with a SHA256 digest.
* Partial Spearman adjusting for TN vs non-TN; DE by tertiles (quartiles as sensitivity).
"""

from __future__ import annotations

import hashlib
import json
import logging
from datetime import UTC, datetime
from typing import Any

import numpy as np
import pandas as pd

from . import __version__
from .annotations import build_subtype_table
from .audit import CMP_NAME_TIERS
from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .differential_expression import sensitive_vs_resistant
from .statistics import bh_fdr, partial_spearman_many, spearman_many

logger = logging.getLogger(__name__)

FDR_HIT = 0.10
SIGNATURE_SIZE = 50
METRICS = ("ln_ic50", "auc")


def filter_genes_discovery(expr: pd.DataFrame, min_log2: float = 1.0, min_frac: float = 0.2,
                           top_variable: int = 5000) -> tuple[list[str], dict[str, int]]:
    """Abundance then variance filter, fitted on the rows of ``expr`` (discovery lines)."""
    expressed = (expr >= min_log2).mean() >= min_frac
    kept = expr.columns[expressed]
    var = expr[kept].var(ddof=1).sort_values(ascending=False, kind="mergesort")
    top = list(var.index[:top_variable])
    return sorted(top), {"genes_input": expr.shape[1], "genes_expressed": int(expressed.sum()),
                         "genes_tested": len(top)}


def associate(expr: pd.DataFrame, resp: pd.DataFrame, tn: pd.Series) -> pd.DataFrame:
    """Per-gene association table for one drug (both metrics, partial, DE)."""
    parts = []
    for metric in METRICS:
        y = resp[metric]
        r = spearman_many(expr.loc[y.index], y)
        r["fdr"] = bh_fdr(r["p_value"])
        pr = partial_spearman_many(expr.loc[y.index], y, tn)
        pr["partial_fdr"] = bh_fdr(pr["partial_p_value"])
        parts.append(pd.concat([r, pr], axis=1).add_suffix(f"_{metric}"))
    tab = pd.concat(parts, axis=1)
    tab = tab.drop(columns=["n_auc"]).rename(columns={"n_ln_ic50": "n_cell_lines"})
    tab["same_sign"] = np.sign(tab["rho_ln_ic50"]) == np.sign(tab["rho_auc"])
    tab["score"] = (tab["rho_ln_ic50"] + tab["rho_auc"]) / 2
    tab["direction"] = np.where(tab["score"] > 0, "higher expression ~ resistance",
                                "higher expression ~ sensitivity")
    tab["discovery_hit"] = tab["same_sign"] & ((tab["fdr_ln_ic50"] < FDR_HIT)
                                               | (tab["fdr_auc"] < FDR_HIT))
    de = sensitive_vs_resistant(expr.loc[resp.index], resp["ln_ic50"])
    return pd.concat([tab, de], axis=1)


def select_signature(tab: pd.DataFrame, size: int = SIGNATURE_SIZE) -> tuple[pd.DataFrame, str]:
    """Pre-registered signature rule; returns the signature rows and the pool used."""
    pool = tab[tab["discovery_hit"]]
    basis = "discovery hits"
    if len(pool) < size:
        pool = tab[tab["same_sign"]]
        basis = (f"all same-sign genes (only {int(tab['discovery_hit'].sum())} hits "
                 f"< {size})")
    sig = pool.reindex(pool["score"].abs().sort_values(ascending=False, kind="mergesort")
                       .index).head(size)
    return sig, basis


def run_discovery(cfg: ProjectConfig) -> dict[str, Any]:
    root, proc = cfg.root, cfg.path("processed")
    tables, figs = cfg.path("tables"), cfg.path("figures")
    expr_all = pd.read_csv(proc / "expression_breast_log2tpm.csv.gz", index_col=0)
    ann = pd.read_csv(proc / "gene_annotation.csv", index_col=0)
    gresp = pd.read_csv(proc / "response_gdsc2.csv", dtype={"model_id": str})
    models = pd.read_csv(require_in_manifest(cfg.path("manifest"), "cell_model_passports",
                                             "model_list", root), low_memory=False,
                         dtype={"model_id": str})

    subtypes, sub_stats = build_subtype_table(
        require_in_manifest(cfg.path("manifest"), "dai2017_subtypes", "fulltext_xml", root),
        models, expr_all, ann["hgnc_symbol"], CMP_NAME_TIERS)
    subtypes.to_csv(tables / "cell_line_subtypes.csv")

    drugs = list(gresp["drug"].unique())
    line_sets = {d: frozenset(gresp.loc[gresp["drug"] == d, "model_id"]) for d in drugs}
    disc = sorted(set.union(*map(set, line_sets.values())))
    genes, fstats = filter_genes_discovery(expr_all.loc[disc])
    expr = expr_all.loc[disc, genes]
    tn = (subtypes.loc[disc, "subtype_group"] == "TN").astype(float)
    sym = ann["hgnc_symbol"]

    summary_rows, results, signatures = [], {}, {}
    for drug in drugs:
        resp = gresp[gresp["drug"] == drug].set_index("model_id")[list(METRICS)]
        tab = associate(expr.loc[resp.index], resp, tn.loc[resp.index])
        tab.insert(0, "hgnc_symbol", tab.index.map(sym))
        tab.insert(1, "mean_log2_tpm", expr.loc[resp.index].mean().round(3))
        tab = tab.sort_values("p_value_ln_ic50", kind="mergesort")
        tab.index.name = "ensembl_gene_id"
        tab.to_csv(tables / f"{drug}_biomarkers.csv")
        sig, basis = select_signature(tab)
        signatures[drug] = (sig, basis)
        results[drug] = tab
        grp = subtypes.loc[resp.index, "subtype_group"].value_counts()
        top = tab.reindex(tab["score"].abs().sort_values(ascending=False).index).head(50)
        summary_rows.append({
            "drug": drug, "n_cell_lines": len(resp),
            "n_luminal": int(grp.get("Luminal", 0)), "n_her2": int(grp.get("HER2", 0)),
            "n_tn": int(grp.get("TN", 0)),
            "n_subtype_derived": int((subtypes.loc[resp.index, "subtype_source"]
                                      == "derived").sum()),
            **fstats,
            "n_fdr10_ln_ic50": int((tab["fdr_ln_ic50"] < 0.10).sum()),
            "n_fdr10_auc": int((tab["fdr_auc"] < 0.10).sum()),
            "n_fdr05_ln_ic50": int((tab["fdr_ln_ic50"] < 0.05).sum()),
            "n_fdr05_auc": int((tab["fdr_auc"] < 0.05).sum()),
            "min_fdr_ln_ic50": float(tab["fdr_ln_ic50"].min()),
            "min_fdr_auc": float(tab["fdr_auc"].min()),
            "n_discovery_hits": int(tab["discovery_hit"].sum()),
            "n_hits_resistance": int((tab["discovery_hit"] & (tab["score"] > 0)).sum()),
            "n_hits_sensitivity": int((tab["discovery_hit"] & (tab["score"] < 0)).sum()),
            "max_abs_rho_ln_ic50": float(tab["rho_ln_ic50"].abs().max()),
            "max_abs_rho_auc": float(tab["rho_auc"].abs().max()),
            "spearman_rho_ln_ic50_vs_auc_across_genes": float(
                tab[["rho_ln_ic50", "rho_auc"]].corr(method="spearman").iloc[0, 1]),
            "top50_median_abs_rho_ln_ic50": float(top["rho_ln_ic50"].abs().median()),
            "top50_median_abs_partial_rho_ln_ic50": float(
                top["partial_rho_ln_ic50"].abs().median()),
            "top50_sign_kept_after_tn_adjustment": int(
                (np.sign(top["rho_ln_ic50"]) == np.sign(top["partial_rho_ln_ic50"])).sum()),
            "n_partial_fdr10_ln_ic50": int((tab["partial_fdr_ln_ic50"] < 0.10).sum()),
            "n_de_tertile_fdr10": int((tab["de_tertile_fdr"] < 0.10).sum()),
            "n_de_quartile_fdr10": int((tab["de_quartile_fdr"] < 0.10).sum()),
            "signature_size": len(sig), "signature_basis": basis,
            "signature_n_resistance": int((sig["score"] > 0).sum()),
            "signature_n_sensitivity": int((sig["score"] < 0).sum()),
        })
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(tables / "biomarker_summary.csv", index=False)
    lock = _lock_signatures(signatures, sym, tables)
    from .discovery_figures import discovery_figures

    discovery_figures(results, signatures, expr, gresp, subtypes, sym, figs)
    return {"summary": summary, "results": results, "lock": lock, "subtype_stats": sub_stats}


def _lock_signatures(signatures, sym: pd.Series, tables) -> dict[str, Any]:
    """Write the locked signatures (genes, signs, weights) with a SHA256 digest."""
    rows = []
    for drug, (sig, basis) in signatures.items():
        for gid, r in sig.iterrows():
            rows.append({"drug": drug, "ensembl_gene_id": gid, "hgnc_symbol": sym.get(gid),
                         "direction": "resistance" if r["score"] > 0 else "sensitivity",
                         "score": round(float(r["score"]), 6),
                         "rho_ln_ic50": round(float(r["rho_ln_ic50"]), 6),
                         "rho_auc": round(float(r["rho_auc"]), 6),
                         "fdr_ln_ic50": float(r["fdr_ln_ic50"]), "fdr_auc": float(r["fdr_auc"]),
                         "discovery_hit": bool(r["discovery_hit"]), "selection_basis": basis})
    df = pd.DataFrame(rows)
    payload = df[["drug", "ensembl_gene_id", "direction"]].to_csv(index=False).encode()
    digest = hashlib.sha256(payload).hexdigest()
    lock_path = tables / "signature_lock.json"
    if lock_path.exists():
        previous = json.loads(lock_path.read_text())
        if previous["sha256_drug_gene_direction"] == digest:
            logger.info("Signatures unchanged; keeping original lock (%s)",
                        previous["locked_utc"])
            df.to_csv(tables / "locked_signatures.csv", index=False)
            return previous
        raise RuntimeError(
            "Discovery produced signatures that differ from the existing lock "
            f"({previous['sha256_drug_gene_direction'][:12]} -> {digest[:12]}). Downstream "
            "results used the locked version. Delete signature_lock.json deliberately (and "
            "record a protocol amendment) to re-lock.")
    lock = {"locked_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "software_version": __version__,
            "sha256_drug_gene_direction": digest,
            "n_genes": {d: int((df["drug"] == d).sum()) for d in df["drug"].unique()},
            "rule": "top 50 same-sign genes by |mean(rho_LN_IC50, rho_AUC)| among discovery "
                    "hits (FDR<0.10 either metric), else among all same-sign genes"}
    df.to_csv(tables / "locked_signatures.csv", index=False)
    lock_path.write_text(json.dumps(lock, indent=2))
    return lock
