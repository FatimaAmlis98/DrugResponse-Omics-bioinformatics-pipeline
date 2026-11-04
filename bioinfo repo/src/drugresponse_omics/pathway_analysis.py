"""Phase 5: pathway-level analysis (protocol §3.5 and the 2026-11-03 amendment).

Two complementary analyses, both on DISCOVERY data only:

1. GSEApy prerank of the gene score mean(ρ_LN_IC50, ρ_AUC) against MSigDB collections
   (Hallmark primary; Reactome and GO:BP secondary). Rankings: primary (5,000 tested
   genes), sensitivity (all expressed genes) and TN-adjusted (mean partial ρ).
2. Single-sample, rank-based pathway scores (within-sample percentile ranks; set score =
   mean member percentile − 0.5), correlated with LN_IC50 and AUC. These are the
   pathway-level features used for replication and robustness (Phases 6–7). Because the
   score uses only within-sample ranks it is comparable across platforms.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import gseapy as gp
import pandas as pd

from .biomarker_discovery import METRICS, filter_genes_discovery
from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .statistics import bh_fdr, partial_spearman_many, spearman_many

logger = logging.getLogger(__name__)

COLLECTIONS = {"hallmark": "Hallmark", "reactome": "Reactome", "go_bp": "GO:BP"}
MIN_SIZE, MAX_SIZE, PERMUTATIONS = 15, 500, 1000
CANDIDATE_HALLMARKS = [
    "HALLMARK_APOPTOSIS", "HALLMARK_DNA_REPAIR", "HALLMARK_G2M_CHECKPOINT",
    "HALLMARK_E2F_TARGETS", "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_P53_PATHWAY",
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "HALLMARK_XENOBIOTIC_METABOLISM",
    "HALLMARK_ESTROGEN_RESPONSE_EARLY", "HALLMARK_ESTROGEN_RESPONSE_LATE",
]


def read_gmt(path: Path) -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    for line in Path(path).read_text().splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            sets[parts[0]] = [g for g in parts[2:] if g]
    if not sets:
        raise ValueError(f"No gene sets read from {path}")
    return sets


def single_sample_scores(expr_sym: pd.DataFrame, sets: dict[str, list[str]],
                         min_size: int = MIN_SIZE, max_size: int = MAX_SIZE) -> pd.DataFrame:
    """Rank-based single-sample pathway scores (samples × sets).

    Each gene's within-sample percentile rank is computed over all columns of
    ``expr_sym`` (gene symbols); a set's score is the mean percentile of its members
    present in the matrix, minus 0.5 (0 = members ranked like an average gene).
    Sets with fewer than ``min_size`` or more than ``max_size`` members present are skipped.
    """
    pct = expr_sym.rank(axis=1, method="average", pct=True)
    return scores_from_percentiles(pct, sets, min_size, max_size)


def scores_from_percentiles(pct: pd.DataFrame, sets: dict[str, list[str]],
                            min_size: int = MIN_SIZE, max_size: int = MAX_SIZE) -> pd.DataFrame:
    """Set scores from a precomputed within-sample percentile matrix (reused in resampling)."""
    cols = {g: i for i, g in enumerate(pct.columns)}
    arr = pct.to_numpy(float)
    out = {}
    for name, genes in sets.items():
        idx = [cols[g] for g in genes if g in cols]
        if min_size <= len(idx) <= max_size:
            out[name] = arr[:, idx].mean(axis=1) - 0.5
    return pd.DataFrame(out, index=pct.index)


def prerank(rank: pd.Series, sets: dict[str, list[str]], seed: int) -> pd.DataFrame:
    """GSEApy prerank with the pre-registered settings; numeric columns coerced."""
    res = gp.prerank(rnk=rank.sort_values(ascending=False), gene_sets=sets, min_size=MIN_SIZE,
                     max_size=MAX_SIZE, permutation_num=PERMUTATIONS, seed=seed, outdir=None,
                     no_plot=True, threads=4, verbose=False).res2d.copy()
    for c in ("ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"):
        res[c] = pd.to_numeric(res[c], errors="coerce")
    res["set_size_tested"] = res["Tag %"].astype(str).str.split("/").str[1].astype(int)
    return res.rename(columns={"Term": "pathway", "NOM p-val": "nom_p", "FDR q-val": "fdr",
                               "FWER p-val": "fwer_p", "Lead_genes": "leading_edge"}).drop(
        columns=["Name"])


def run_pathways(cfg: ProjectConfig) -> dict[str, Any]:
    root, proc = cfg.root, cfg.path("processed")
    tables, figs = cfg.path("tables"), cfg.path("figures")
    seed = cfg.seed
    expr_all = pd.read_csv(proc / "expression_breast_log2tpm.csv.gz", index_col=0)
    sym = pd.read_csv(proc / "gene_annotation.csv", index_col=0)["hgnc_symbol"]
    gresp = pd.read_csv(proc / "response_gdsc2.csv", dtype={"model_id": str})
    subtypes = pd.read_csv(tables / "cell_line_subtypes.csv", index_col=0)
    sets = {k: read_gmt(require_in_manifest(cfg.path("manifest"), "msigdb", k, root))
            for k in COLLECTIONS}

    disc = sorted(set(gresp["model_id"]))
    _, fstats = filter_genes_discovery(expr_all.loc[disc])
    expressed = expr_all.columns[(expr_all.loc[disc] >= 1.0).mean() >= 0.2]
    tn = (subtypes.loc[disc, "subtype_group"] == "TN").astype(float)

    # ---- single-sample scores (expression only; all 72 models) on expressed genes
    expr_sym = expr_all[expressed].rename(columns=sym)
    scores = {k: single_sample_scores(expr_sym, s) for k, s in sets.items()}
    for k, sc in scores.items():
        sc.to_csv(proc / f"pathway_scores_{k}.csv.gz")

    prerank_rows, ss_rows, gene_rows = [], [], []
    for drug in gresp["drug"].unique():
        resp = gresp[gresp["drug"] == drug].set_index("model_id")[list(METRICS)]
        tested = pd.read_csv(tables / f"{drug}_biomarkers.csv", index_col=0).index
        X = expr_all.loc[resp.index, expressed]
        g = pd.DataFrame(index=expressed)
        for m in METRICS:
            g[f"rho_{m}"] = spearman_many(X, resp[m])["rho"]
            g[f"partial_rho_{m}"] = partial_spearman_many(X, resp[m], tn.loc[resp.index])[
                "partial_rho"]
        g["score"] = g[["rho_ln_ic50", "rho_auc"]].mean(axis=1)
        g["score_tn_adjusted"] = g[["partial_rho_ln_ic50", "partial_rho_auc"]].mean(axis=1)
        g["symbol"] = g.index.map(sym)
        g["in_primary_universe"] = g.index.isin(tested)
        gene_rows.append(g.assign(drug=drug))
        rankings = {
            "primary": g.loc[g["in_primary_universe"]].set_index("symbol")["score"],
            "all_expressed": g.set_index("symbol")["score"],
            "tn_adjusted": g.set_index("symbol")["score_tn_adjusted"],
        }
        for coll, gs in sets.items():
            for rk_name, rk in rankings.items():
                if coll != "hallmark" and rk_name != "primary":
                    continue  # secondary collections: primary ranking only (pre-registered)
                res = prerank(rk[~rk.index.duplicated()], gs, seed)
                res.insert(0, "drug", drug)
                res.insert(1, "collection", COLLECTIONS[coll])
                res.insert(2, "ranking", rk_name)
                res.insert(3, "n_genes_ranked", int(rk.size))
                prerank_rows.append(res)
            sc = scores[coll].loc[resp.index]
            for m in METRICS:
                r = spearman_many(sc, resp[m])
                r["fdr"] = bh_fdr(r["p_value"])
                pr = partial_spearman_many(sc, resp[m], tn.loc[resp.index])
                ss_rows.append(pd.concat([r, pr], axis=1).assign(
                    drug=drug, collection=COLLECTIONS[coll], metric=m).rename_axis(
                    "pathway").reset_index())

    pre = pd.concat(prerank_rows, ignore_index=True)
    ss = pd.concat(ss_rows, ignore_index=True)
    for drug in pre["drug"].unique():
        pre[pre["drug"] == drug].sort_values(["collection", "ranking", "nom_p"]).to_csv(
            tables / f"{drug}_pathways.csv", index=False)
    ss.to_csv(tables / "pathway_single_sample_associations.csv", index=False)
    pd.concat(gene_rows).to_csv(proc / "gene_scores_all_expressed.csv.gz")

    cand = pre[(pre["collection"] == "Hallmark") & pre["pathway"].isin(CANDIDATE_HALLMARKS)]
    cand = cand.pivot_table(index="pathway", columns=["drug", "ranking"],
                            values=["NES", "fdr"]).round(3)
    cand.to_csv(tables / "candidate_processes.csv")

    summary = _summary(pre, ss, fstats, len(expressed))
    summary.to_csv(tables / "pathway_summary.csv", index=False)
    from .pathway_figures import pathway_figures

    pathway_figures(pre, ss, figs)
    return {"prerank": pre, "single_sample": ss, "summary": summary}


def _summary(pre: pd.DataFrame, ss: pd.DataFrame, fstats, n_expressed: int) -> pd.DataFrame:
    rows = []
    for (drug, coll, rk), d in pre.groupby(["drug", "collection", "ranking"]):
        rows.append({"analysis": "prerank", "drug": drug, "collection": coll, "ranking": rk,
                     "n_sets_tested": len(d), "n_fdr25": int((d["fdr"] < 0.25).sum()),
                     "n_fdr05": int((d["fdr"] < 0.05).sum()),
                     "n_fdr25_pos_NES_resistance": int(((d["fdr"] < 0.25) & (d["NES"] > 0)).sum()),
                     "n_fdr25_neg_NES_sensitivity": int(((d["fdr"] < 0.25)
                                                         & (d["NES"] < 0)).sum()),
                     "n_genes_ranked": int(d["n_genes_ranked"].iloc[0])})
    for (drug, coll, m), d in ss.groupby(["drug", "collection", "metric"]):
        rows.append({"analysis": f"single_sample_{m}", "drug": drug, "collection": coll,
                     "ranking": "", "n_sets_tested": len(d),
                     "n_fdr25": int((d["fdr"] < 0.25).sum()),
                     "n_fdr05": int((d["fdr"] < 0.05).sum()),
                     "n_fdr10": int((d["fdr"] < 0.10).sum()),
                     "max_abs_rho": round(float(d["rho"].abs().max()), 3),
                     "n_genes_ranked": n_expressed})
    return pd.DataFrame(rows)
