"""Phase 6: cross-screen replication of locked discovery results in CTRP v2.

Pre-registered in docs/final_research_protocol.md (§3.6 and the 2026-11-03 amendment).
Discovery features and signatures are read from Phase 4/5 outputs and never modified.

Caveat built into every output: most CTRP breast lines are also GDSC2 discovery lines and
share the same CMP expression profile, so replication on "all" and "shared" line sets
measures agreement between response assays, not independent biological validation.
Epirubicin is replicated against CTRP doxorubicin (within-class, cross-compound).
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .pathway_analysis import COLLECTIONS, prerank, read_gmt
from .statistics import bh_fdr, spearman_many

logger = logging.getLogger(__name__)

CTRP_OUTCOMES = {"auc_full": "primary", "auc_shared_range": "secondary"}
MIN_INFERENCE_N = 8


def signature_score(expr: pd.DataFrame, sig: pd.DataFrame) -> pd.Series:
    """Mean z of resistance genes minus mean z of sensitivity genes (z within ``expr`` rows)."""
    genes = [g for g in sig["ensembl_gene_id"] if g in expr.columns]
    z = expr[genes]
    z = (z - z.mean()) / z.std(ddof=0).replace(0, np.nan)
    d = sig.set_index("ensembl_gene_id").loc[genes, "direction"]
    up, dn = d.index[d == "resistance"], d.index[d == "sensitivity"]
    s = z[up].mean(axis=1) if len(up) else 0.0
    if len(dn):
        s = s - z[dn].mean(axis=1)
    return pd.Series(s, index=expr.index, name="signature_score")


def sign_concordance(disc: pd.Series, rep: pd.Series) -> dict[str, float]:
    """Fraction of features whose replication sign matches discovery; one-sided binomial."""
    j = pd.concat([disc, rep], axis=1, join="inner").dropna()
    n = len(j)
    k = int((np.sign(j.iloc[:, 0]) == np.sign(j.iloc[:, 1])).sum())
    p = stats.binomtest(k, n, 0.5, alternative="greater").pvalue if n else float("nan")
    return {"n_features": n, "n_concordant": k, "frac_concordant": k / n if n else np.nan,
            "binom_p_one_sided": p}


def effect_correlation(disc: pd.Series, rep: pd.Series) -> dict[str, float]:
    j = pd.concat([disc, rep], axis=1, join="inner").dropna()
    r = stats.spearmanr(j.iloc[:, 0], j.iloc[:, 1])
    return {"n_features_all": len(j), "spearman_r_effects": float(r.statistic),
            "spearman_r_p": float(r.pvalue)}


def replicate_level(disc_effect: pd.Series, supported: pd.Index, X: pd.DataFrame,
                    y: pd.Series) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Per-feature CTRP association and level-wide replication metrics."""
    rep = spearman_many(X.loc[y.index, disc_effect.index], y)
    rep["fdr"] = bh_fdr(rep["p_value"])
    rep.insert(0, "discovery_effect", disc_effect)
    rep["discovery_supported"] = rep.index.isin(supported)
    rep["sign_concordant"] = np.sign(rep["discovery_effect"]) == np.sign(rep["rho"])
    metrics = {
        **effect_correlation(disc_effect, rep["rho"]),
        **{f"supported_{k}": v for k, v in
           sign_concordance(disc_effect.loc[supported], rep.loc[supported, "rho"]).items()},
        "n_fdr10_in_ctrp": int((rep["fdr"] < 0.10).sum()),
        "n_supported_fdr10_same_sign": int(((rep["fdr"] < 0.10) & rep["discovery_supported"]
                                            & rep["sign_concordant"]).sum()),
    }
    return rep, metrics


def _line_sets(ctrp_lines: set[str], disc_lines: set[str]) -> dict[str, list[str]]:
    return {"all_ctrp": sorted(ctrp_lines), "shared": sorted(ctrp_lines & disc_lines),
            "ctrp_only": sorted(ctrp_lines - disc_lines)}


def run_validation(cfg: ProjectConfig) -> dict[str, Any]:
    proc, tables, figs = cfg.path("processed"), cfg.path("tables"), cfg.path("figures")
    expr = pd.read_csv(proc / "expression_breast_log2tpm.csv.gz", index_col=0)
    sym = pd.read_csv(proc / "gene_annotation.csv", index_col=0)["hgnc_symbol"]
    gresp = pd.read_csv(proc / "response_gdsc2.csv", dtype={"model_id": str})
    cresp = pd.read_csv(proc / "response_ctrp.csv", dtype={"model_id": str})
    locked = pd.read_csv(tables / "locked_signatures.csv")
    ss_disc = pd.read_csv(tables / "pathway_single_sample_associations.csv")
    scores = {k: pd.read_csv(proc / f"pathway_scores_{k}.csv.gz", index_col=0)
              for k in COLLECTIONS}
    hallmark = read_gmt(require_in_manifest(cfg.path("manifest"), "msigdb", "hallmark",
                                            cfg.root))

    summary, gene_rows, path_rows, sig_rows, gsea_rows = [], [], [], [], []
    for drug in gresp["drug"].unique():
        disc_lines = set(gresp.loc[gresp["drug"] == drug, "model_id"])
        c = cresp[cresp["drug"] == drug].set_index("model_id")
        relation = c["relation"].iloc[0]
        compound = c["compound"].iloc[0]
        genes_tab = pd.read_csv(tables / f"{drug}_biomarkers.csv", index_col=0)
        g_effect = genes_tab["score"]
        sig = locked[locked["drug"] == drug]
        g_supported = pd.Index(sig["ensembl_gene_id"])

        p_disc = ss_disc[ss_disc["drug"] == drug].pivot_table(
            index=["collection", "pathway"], columns="metric", values=["rho", "fdr"])
        for outcome, role in CTRP_OUTCOMES.items():
            y_all = c[outcome].dropna()
            for set_name, lines in _line_sets(set(y_all.index), disc_lines).items():
                y = y_all.loc[lines]
                n = len(y)
                base = {"drug": drug, "ctrp_compound": compound, "relation": relation,
                        "ctrp_outcome": outcome, "outcome_role": role, "line_set": set_name,
                        "n_lines": n, "inference": n >= MIN_INFERENCE_N}
                if n < MIN_INFERENCE_N:
                    summary.append({**base, "level": "all",
                                    "note": f"n={n} < {MIN_INFERENCE_N}: descriptive only"})
                    s = signature_score(expr.loc[y.index], sig)
                    sig_rows.append({**base, "signature_rho": stats.spearmanr(s, y).statistic
                                     if n >= 3 else np.nan, "signature_p_one_sided": np.nan})
                    continue
                # genes
                rep, m = replicate_level(g_effect, g_supported, expr, y)
                summary.append({**base, "level": "gene", **m})
                gene_rows.append(rep.assign(hgnc_symbol=rep.index.map(sym), **base))
                # pathways
                for coll, label in COLLECTIONS.items():
                    pd_ = p_disc.loc[label]
                    eff = pd_["rho"].mean(axis=1)
                    sup = pd_.index[(pd_["fdr"] < 0.25).any(axis=1)]
                    if len(sup) < 10:
                        sup = eff.abs().nlargest(10).index
                    rep_p, mp = replicate_level(eff, sup, scores[coll], y)
                    summary.append({**base, "level": f"pathway:{label}", **mp})
                    path_rows.append(rep_p.assign(collection=label, **base).rename_axis(
                        "pathway").reset_index())
                # locked signature
                s = signature_score(expr.loc[y.index], sig)
                r = stats.spearmanr(s, y)
                p1 = r.pvalue / 2 if r.statistic > 0 else 1 - r.pvalue / 2
                sig_rows.append({**base, "signature_rho": float(r.statistic),
                                 "signature_p_one_sided": float(p1),
                                 "n_signature_genes": len(sig)})
                # GSEA-level replication (primary outcome, all lines only)
                if outcome == "auc_full" and set_name == "all_ctrp":
                    rk = rep.assign(sym=rep.index.map(sym)).set_index("sym")["rho"]
                    gs = prerank(rk[~rk.index.duplicated()], hallmark, cfg.seed)
                    dnes = pd.read_csv(tables / f"{drug}_pathways.csv")
                    dnes = dnes[(dnes["collection"] == "Hallmark")
                                & (dnes["ranking"] == "primary")].set_index("pathway")
                    j = gs.set_index("pathway")[["NES", "fdr"]].join(
                        dnes[["NES", "fdr"]], lsuffix="_ctrp", rsuffix="_discovery",
                        how="inner")
                    rr = stats.spearmanr(j["NES_discovery"], j["NES_ctrp"])
                    dsig = j[j["fdr_discovery"] < 0.25]
                    gsea_rows.append({**base, "n_sets": len(j),
                                      "spearman_nes": float(rr.statistic),
                                      "spearman_nes_p": float(rr.pvalue),
                                      "n_disc_fdr25": len(dsig),
                                      "n_disc_fdr25_same_sign": int(
                                          (np.sign(dsig["NES_discovery"])
                                           == np.sign(dsig["NES_ctrp"])).sum()),
                                      "n_disc_fdr25_same_sign_ctrp_fdr25": int(
                                          ((np.sign(dsig["NES_discovery"])
                                            == np.sign(dsig["NES_ctrp"]))
                                           & (dsig["fdr_ctrp"] < 0.25)).sum())})
                    j.assign(drug=drug).to_csv(tables / f"{drug}_ctrp_gsea_hallmark.csv")

    summ = pd.DataFrame(summary)
    summ.to_csv(tables / "ctrp_validation.csv", index=False)
    genes_out = pd.concat(gene_rows).rename_axis("ensembl_gene_id").reset_index()
    genes_out.to_csv(tables / "biomarker_replication.csv", index=False)
    paths_out = pd.concat(path_rows, ignore_index=True)
    paths_out.to_csv(tables / "pathway_replication.csv", index=False)
    pd.DataFrame(sig_rows).to_csv(tables / "signature_replication.csv", index=False)
    pd.DataFrame(gsea_rows).to_csv(tables / "gsea_replication.csv", index=False)
    from .validation_figures import comparison_figure, validation_figures

    comparison_figure(summ, figs)
    validation_figures(genes_out, paths_out, pd.DataFrame(sig_rows), expr, locked, cresp,
                       figs)
    return {"summary": summ}
