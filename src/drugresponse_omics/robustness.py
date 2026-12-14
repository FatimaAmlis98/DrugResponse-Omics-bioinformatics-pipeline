"""Phase 7: robustness, stability and the gene-vs-pathway reproducibility test (H1).

Implements docs/final_research_protocol.md §3.7–3.8 and the 2026-11-03 amendment.

H1 statistic: Δ = r_pathway − r_gene, where r is the Spearman correlation, across features,
between discovery effects (GDSC2, mean ρ of LN_IC50 and AUC) and CTRP ρ (full-range AUC).
Inference: (i) 2,000 bootstrap resamples of cell lines (shared lines resampled jointly),
(ii) a size-matched random-gene-set null for the pathway level. H1 is supported only if
the bootstrap CI excludes 0 AND observed Δ exceeds the 95th percentile of Δ_null.

Matched-universe sensitivity (added 2026-12-14, after the primary results; not part of the
protocol's decision rule): the primary gene side uses the 5,000 most variable expressed genes,
while Hallmark scores are built from all expressed genes. Because high-variance genes may
replicate better, H1 is repeated with ALL expressed genes on the gene side, i.e. the same
universe the pathway scores and the random-set null draw from. It uses its own random stream,
so the primary tables are unchanged.

Stability score (descriptive, defined before use): for a feature, the fraction of
discovery-line bootstrap resamples in which its effect has the same sign as on the full
data AND |effect| is at least that resample's median |effect| across features of the same
level. Range 0–1; a feature with a consistently large effect scores near 1. A null feature does
NOT score 0.25: bootstrap resamples are centred on the observed data, so even a noise
feature keeps its observed sign more than half the time (synthetic test: median ≈ 0.38).
The null reference is therefore calibrated empirically per drug and level by recomputing
the score after permuting the response vector (N_PERM_STAB permutations × N_BOOT_PERM
bootstraps); only scores above that reference indicate stability beyond chance.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .biomarker_discovery import filter_genes_discovery
from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .pathway_analysis import read_gmt, scores_from_percentiles
from .statistics import partial_spearman_many, spearman_matrix
from .validation import signature_score

logger = logging.getLogger(__name__)

N_BOOT_H1, N_NULL, N_BOOT_STAB = 2000, 200, 1000
N_PERM_STAB, N_BOOT_PERM = 5, 200


# --------------------------------------------------------------------------- primitives
def discovery_effect(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Mean Spearman ρ of each feature with the columns of Y (LN_IC50, AUC)."""
    return np.nanmean(spearman_matrix(X, Y), axis=1)


def effect_agreement(disc: np.ndarray, rep: np.ndarray) -> float:
    ok = np.isfinite(disc) & np.isfinite(rep)
    return float(stats.spearmanr(disc[ok], rep[ok]).statistic) if ok.sum() > 3 else np.nan


def stability_scores(X: np.ndarray, Y: np.ndarray, n_boot: int, rng: np.random.Generator
                     ) -> tuple[np.ndarray, np.ndarray]:
    """Stability score and bootstrap sign-agreement per feature (see module docstring)."""
    full = discovery_effect(X, Y)
    hits = np.zeros(X.shape[1])
    sign_ok = np.zeros(X.shape[1])
    n = X.shape[0]
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        e = discovery_effect(X[idx], Y[idx])
        same = np.sign(e) == np.sign(full)
        big = np.abs(e) >= np.nanmedian(np.abs(e))
        hits += same & big
        sign_ok += same
    return hits / n_boot, sign_ok / n_boot


def permutation_null_stability(X: np.ndarray, Y: np.ndarray, rng: np.random.Generator,
                               n_perm: int = N_PERM_STAB, n_boot: int = N_BOOT_PERM
                               ) -> np.ndarray:
    """Stability scores of all features after permuting response rows (pooled)."""
    out = []
    for _ in range(n_perm):
        perm = rng.permutation(len(Y))
        out.append(stability_scores(X, Y[perm], n_boot, rng)[0])
    return np.concatenate(out)


def top_k(effect: pd.Series, k: int = 50) -> set:
    return set(effect.abs().nlargest(k).index)


def jaccard(a: set, b: set) -> float:
    return len(a & b) / len(a | b) if a | b else np.nan


# --------------------------------------------------------------------------- H1
H1_MATCHED_SEED_OFFSET = 1  # separate random stream for the matched-universe sensitivity
def h1_bootstrap(Xg_d, Xp_d, Yd, Xg_c, Xp_c, yc, disc_ids, ctrp_ids, n_boot, rng):
    """Bootstrap distribution of (r_gene, r_pathway, Δ) resampling the union of lines."""
    union = sorted(set(disc_ids) | set(ctrp_ids))
    dpos = {m: i for i, m in enumerate(disc_ids)}
    cpos = {m: i for i, m in enumerate(ctrp_ids)}
    out = np.full((n_boot, 3), np.nan)
    for b in range(n_boot):
        draw = rng.choice(union, size=len(union), replace=True)
        di = np.array([dpos[m] for m in draw if m in dpos])
        ci = np.array([cpos[m] for m in draw if m in cpos])
        if len(di) < 10 or len(ci) < 10:
            continue
        rg = effect_agreement(discovery_effect(Xg_d[di], Yd[di]),
                              spearman_matrix(Xg_c[ci], yc[ci])[:, 0])
        rp = effect_agreement(discovery_effect(Xp_d[di], Yd[di]),
                              spearman_matrix(Xp_c[ci], yc[ci])[:, 0])
        out[b] = (rg, rp, rp - rg)
    return out


def h1_matched_universe(Xg_d, Xp_d, Yd, Xg_c, Xp_c, yc, disc_ids, ctrp_ids, n_boot, rng
                        ) -> dict[str, float]:
    """H1 statistics with the gene side built from the same universe as the pathway side.

    Callers pass every expressed gene (no variance filter) as ``Xg_*``. Returns observed
    r_gene, r_pathway and Δ with percentile bootstrap CIs (same resampling as the primary test).
    """
    r_gene = effect_agreement(discovery_effect(Xg_d, Yd), spearman_matrix(Xg_c, yc)[:, 0])
    r_path = effect_agreement(discovery_effect(Xp_d, Yd), spearman_matrix(Xp_c, yc)[:, 0])
    boots = h1_bootstrap(Xg_d, Xp_d, Yd, Xg_c, Xp_c, yc, disc_ids, ctrp_ids, n_boot, rng)
    lo, hi = np.nanpercentile(boots[:, 2], [2.5, 97.5])
    return {"n_genes": Xg_d.shape[1], "r_gene": r_gene, "r_pathway_hallmark": r_path,
            "delta": r_path - r_gene, "delta_ci_low": float(lo), "delta_ci_high": float(hi),
            "boot_frac_delta_gt0": float(np.nanmean(boots[:, 2] > 0)), "n_boot": n_boot}


def run_robustness(cfg: ProjectConfig) -> dict[str, Any]:
    proc, tables, figs = cfg.path("processed"), cfg.path("tables"), cfg.path("figures")
    rng = np.random.default_rng(cfg.seed)
    rng_matched = np.random.default_rng([cfg.seed, H1_MATCHED_SEED_OFFSET])
    expr = pd.read_csv(proc / "expression_breast_log2tpm.csv.gz", index_col=0)
    sym = pd.read_csv(proc / "gene_annotation.csv", index_col=0)["hgnc_symbol"]
    gresp = pd.read_csv(proc / "response_gdsc2.csv", dtype={"model_id": str})
    cresp = pd.read_csv(proc / "response_ctrp.csv", dtype={"model_id": str})
    subtypes = pd.read_csv(tables / "cell_line_subtypes.csv", index_col=0)
    locked = pd.read_csv(tables / "locked_signatures.csv")
    hallmark = read_gmt(require_in_manifest(cfg.path("manifest"), "msigdb", "hallmark",
                                            cfg.root))
    disc_all = sorted(set(gresp["model_id"]))
    expressed = expr.columns[(expr.loc[disc_all] >= 1.0).mean() >= 0.2]
    expr_sym = expr[expressed].rename(columns=sym)
    pct = expr_sym.rank(axis=1, method="average", pct=True)
    hall_scores = scores_from_percentiles(pct, hallmark)
    set_sizes = {k: sum(g in pct.columns for g in v) for k, v in hallmark.items()
                 if k in hall_scores.columns}
    sym_universe = np.array(pct.columns)

    rows: list[dict[str, Any]] = []
    matched_rows: list[dict[str, Any]] = []
    h1_rows, stab_rows, boot_store = [], [], {}

    def rec(drug, analysis, level, metric, value, **kw):
        rows.append({"drug": drug, "analysis": analysis, "level": level, "metric": metric,
                     "value": value, **kw})

    for drug in gresp["drug"].unique():
        gd = gresp[gresp["drug"] == drug].set_index("model_id")
        cd = cresp[cresp["drug"] == drug].set_index("model_id")["auc_full"].dropna()
        genes = list(pd.read_csv(tables / f"{drug}_biomarkers.csv", index_col=0).index)
        d_ids, c_ids = list(gd.index), list(cd.index)
        Yd = gd[["ln_ic50", "auc"]].to_numpy(float)
        yc = cd.to_numpy(float)[:, None]
        Xg_d, Xg_c = expr.loc[d_ids, genes].to_numpy(), expr.loc[c_ids, genes].to_numpy()
        Xp_d = hall_scores.loc[d_ids].to_numpy()
        Xp_c = hall_scores.loc[c_ids].to_numpy()

        # ---------- H1 observed
        eg_d, eg_c = discovery_effect(Xg_d, Yd), spearman_matrix(Xg_c, yc)[:, 0]
        ep_d, ep_c = discovery_effect(Xp_d, Yd), spearman_matrix(Xp_c, yc)[:, 0]
        r_gene, r_path = effect_agreement(eg_d, eg_c), effect_agreement(ep_d, ep_c)
        delta = r_path - r_gene
        boots = h1_bootstrap(Xg_d, Xp_d, Yd, Xg_c, Xp_c, yc, d_ids, c_ids, N_BOOT_H1, rng)
        boot_store[drug] = boots
        ci = np.nanpercentile(boots[:, 2], [2.5, 97.5])
        # ---------- random-set null
        null = np.empty(N_NULL)
        for k in range(N_NULL):
            rsets = {n: list(rng.choice(sym_universe, size=s, replace=False))
                     for n, s in set_sizes.items()}
            rs = scores_from_percentiles(pct, rsets)
            null[k] = effect_agreement(discovery_effect(rs.loc[d_ids].to_numpy(), Yd),
                                       spearman_matrix(rs.loc[c_ids].to_numpy(), yc)[:, 0])
        d_null = null - r_gene
        q95 = float(np.percentile(d_null, 95))
        supported = bool(ci[0] > 0 and delta > q95)
        h1_rows.append({
            "drug": drug, "relation": cresp.loc[cresp["drug"] == drug, "relation"].iloc[0],
            "n_discovery_lines": len(d_ids), "n_ctrp_lines": len(c_ids),
            "n_shared_lines": len(set(d_ids) & set(c_ids)), "n_genes": len(genes),
            "n_pathways": Xp_d.shape[1], "r_gene": r_gene, "r_pathway_hallmark": r_path,
            "delta": delta, "delta_ci_low": ci[0], "delta_ci_high": ci[1],
            "r_gene_ci_low": np.nanpercentile(boots[:, 0], 2.5),
            "r_gene_ci_high": np.nanpercentile(boots[:, 0], 97.5),
            "r_path_ci_low": np.nanpercentile(boots[:, 1], 2.5),
            "r_path_ci_high": np.nanpercentile(boots[:, 1], 97.5),
            "boot_frac_delta_gt0": float(np.nanmean(boots[:, 2] > 0)),
            "null_r_random_sets_median": float(np.median(null)),
            "null_r_random_sets_q95": float(np.percentile(null, 95)),
            "delta_null_q95": q95,
            "frac_null_r_ge_observed_r_path": float(np.mean(null >= r_path)),
            "n_boot": N_BOOT_H1, "n_null": N_NULL, "H1_supported": supported,
        })

        # ---------- matched-universe sensitivity (all expressed genes; own random stream)
        matched_rows.append({"drug": drug, **h1_matched_universe(
            expr.loc[d_ids, expressed].to_numpy(), Xp_d, Yd,
            expr.loc[c_ids, expressed].to_numpy(), Xp_c, yc, d_ids, c_ids, N_BOOT_H1,
            rng_matched), "primary_r_gene_top5000": r_gene, "primary_delta": delta})

        # ---------- stability (discovery-line bootstrap)
        sg, sg_sign = stability_scores(Xg_d, Yd, N_BOOT_STAB, rng)
        sp, sp_sign = stability_scores(Xp_d, Yd, N_BOOT_STAB, rng)
        sig_ids = set(locked.loc[locked["drug"] == drug, "ensembl_gene_id"])
        stab_rows.append(pd.DataFrame({
            "drug": drug, "level": "gene", "feature": genes,
            "symbol": [sym.get(g) for g in genes], "full_effect": eg_d,
            "stability_score": sg, "bootstrap_sign_agreement": sg_sign,
            "in_locked_signature": [g in sig_ids for g in genes]}))
        stab_rows.append(pd.DataFrame({
            "drug": drug, "level": "pathway:Hallmark", "feature": hall_scores.columns,
            "symbol": hall_scores.columns, "full_effect": ep_d, "stability_score": sp,
            "bootstrap_sign_agreement": sp_sign, "in_locked_signature": False}))
        null_g = permutation_null_stability(Xg_d, Yd, rng)
        null_p = permutation_null_stability(Xp_d, Yd, rng)
        sig_mask = np.array([g in sig_ids for g in genes])
        top_p = np.argsort(-np.abs(ep_d))[:10]
        for lvl, s_all, s_top, nul in (("gene", sg, sg[sig_mask], null_g),
                                       ("pathway:Hallmark", sp, sp[top_p], null_p)):
            q95 = float(np.percentile(nul, 95))
            rec(drug, "stability", lvl, "median_stability_all_features", float(np.median(s_all)))
            rec(drug, "stability", lvl, "median_stability_top_features", float(np.median(s_top)),
                note="genes: 50 locked signature genes; pathways: top 10 by |effect|")
            rec(drug, "stability", lvl, "permutation_null_median", float(np.median(nul)))
            rec(drug, "stability", lvl, "permutation_null_q95", q95)
            rec(drug, "stability", lvl, "frac_all_features_above_null_q95",
                float(np.mean(s_all > q95)))
            rec(drug, "stability", lvl, "frac_top_features_above_null_q95",
                float(np.mean(s_top > q95)))

        # ---------- leave-one-line-out
        full_g = pd.Series(eg_d, index=genes)
        full_p = pd.Series(ep_d, index=hall_scores.columns)
        jg, jp, rgs, rps = [], [], [], []
        for i in range(len(d_ids)):
            keep = np.arange(len(d_ids)) != i
            eg = pd.Series(discovery_effect(Xg_d[keep], Yd[keep]), index=genes)
            ep = pd.Series(discovery_effect(Xp_d[keep], Yd[keep]), index=hall_scores.columns)
            jg.append(jaccard(top_k(full_g), top_k(eg)))
            jp.append(jaccard(top_k(full_p, 10), top_k(ep, 10)))
            rgs.append(effect_agreement(eg.to_numpy(), eg_c))
            rps.append(effect_agreement(ep.to_numpy(), ep_c))
        for lvl, j, r in (("gene", jg, rgs), ("pathway:Hallmark", jp, rps)):
            rec(drug, "leave_one_line_out", lvl, "min_jaccard_top", float(np.min(j)),
                note="top 50 genes / top 10 pathways")
            rec(drug, "leave_one_line_out", lvl, "median_jaccard_top", float(np.median(j)))
            rec(drug, "leave_one_line_out", lvl, "min_replication_r", float(np.min(r)))
            rec(drug, "leave_one_line_out", lvl, "max_replication_r", float(np.max(r)))

        # ---------- response metric
        for lvl, X_d, X_c in (("gene", Xg_d, Xg_c), ("pathway:Hallmark", Xp_d, Xp_c)):
            e_ln = spearman_matrix(X_d, Yd[:, [0]])[:, 0]
            e_auc = spearman_matrix(X_d, Yd[:, [1]])[:, 0]
            rec(drug, "response_metric", lvl, "spearman_effects_lnic50_vs_auc",
                effect_agreement(e_ln, e_auc))
            rec(drug, "response_metric", lvl, "replication_r_using_lnic50_only",
                effect_agreement(e_ln, spearman_matrix(X_c, yc)[:, 0]))
            rec(drug, "response_metric", lvl, "replication_r_using_auc_only",
                effect_agreement(e_auc, spearman_matrix(X_c, yc)[:, 0]))
            ysr = cresp[cresp["drug"] == drug].set_index("model_id")["auc_shared_range"]
            ysr = ysr.reindex(c_ids)
            ok = ysr.notna().to_numpy()
            rec(drug, "response_metric", lvl, "replication_r_ctrp_shared_range_auc",
                effect_agreement(discovery_effect(X_d, Yd),
                                 spearman_matrix(X_c[ok], ysr.to_numpy()[ok, None])[:, 0]))

        # ---------- alternative method: Pearson
        def pearson_eff(X, Y):
            Xz = (X - X.mean(0)) / X.std(0)
            Yz = (Y - Y.mean(0)) / Y.std(0)
            return np.nanmean(Xz.T @ Yz / len(X), axis=1)

        for lvl, X_d, X_c in (("gene", Xg_d, Xg_c), ("pathway:Hallmark", Xp_d, Xp_c)):
            pe_d, pe_c = pearson_eff(X_d, Yd), pearson_eff(X_c, yc)
            rec(drug, "alternative_method_pearson", lvl, "replication_r", effect_agreement(
                pe_d, pe_c))
            rec(drug, "alternative_method_pearson", lvl, "spearman_vs_pearson_effects",
                effect_agreement(pe_d, discovery_effect(X_d, Yd)))
        pe_g = pd.Series(pearson_eff(Xg_d, Yd), index=genes)
        rec(drug, "alternative_method_pearson", "gene", "jaccard_top50_vs_locked",
            jaccard(top_k(pe_g), sig_ids))

        # ---------- expression filtering alternatives
        for label, frac, top in (("expr>=10%", 0.1, 5000), ("expr>=30%", 0.3, 5000),
                                 ("no_variance_filter", 0.2, 10 ** 6)):
            g_alt, _ = filter_genes_discovery(expr.loc[d_ids], min_frac=frac, top_variable=top)
            ea = discovery_effect(expr.loc[d_ids, g_alt].to_numpy(), Yd)
            ea_c = spearman_matrix(expr.loc[c_ids, g_alt].to_numpy(), yc)[:, 0]
            s = pd.Series(ea, index=g_alt)
            rec(drug, "expression_filter", "gene", f"jaccard_top50_vs_locked[{label}]",
                jaccard(top_k(s), sig_ids), n_genes=len(g_alt))
            rec(drug, "expression_filter", "gene", f"replication_r[{label}]",
                effect_agreement(ea, ea_c), n_genes=len(g_alt))

        # ---------- subtype restriction / adjustment
        grp = subtypes["subtype_group"]
        for label, members in (("TN_only", grp.index[grp == "TN"]),
                               ("non_TN", grp.index[grp != "TN"])):
            di = [i for i, m in enumerate(d_ids) if m in set(members)]
            ci_ = [i for i, m in enumerate(c_ids) if m in set(members)]
            rec(drug, f"subtype_{label}", "lines", "n_discovery", len(di))
            rec(drug, f"subtype_{label}", "lines", "n_ctrp", len(ci_))
            if len(di) >= 8 and len(ci_) >= 8:
                for lvl, X_d, X_c in (("gene", Xg_d, Xg_c), ("pathway:Hallmark", Xp_d, Xp_c)):
                    rec(drug, f"subtype_{label}", lvl, "replication_r", effect_agreement(
                        discovery_effect(X_d[di], Yd[di]),
                        spearman_matrix(X_c[ci_], yc[ci_])[:, 0]))
                s = signature_score(expr.loc[[c_ids[i] for i in ci_]],
                                    locked[locked["drug"] == drug])
                r = stats.spearmanr(s, yc[ci_, 0])
                rec(drug, f"subtype_{label}", "signature", "signature_rho_ctrp",
                    float(r.statistic), p_value=float(r.pvalue), n=len(ci_))
        tn = (grp.loc[c_ids] == "TN").astype(float)
        s_all = signature_score(expr.loc[c_ids], locked[locked["drug"] == drug])
        pr = partial_spearman_many(s_all.to_frame(), cd, tn)
        rec(drug, "subtype_adjusted", "signature", "partial_rho_ctrp_adjusting_TN",
            float(pr["partial_rho"].iloc[0]), p_value=float(pr["partial_p_value"].iloc[0]),
            n=len(c_ids))
        for lvl, X_d, X_c in (("gene", Xg_d, Xg_c), ("pathway:Hallmark", Xp_d, Xp_c)):
            Xd_df = pd.DataFrame(X_d, index=d_ids)
            Xc_df = pd.DataFrame(X_c, index=c_ids)
            tnd = (grp.loc[d_ids] == "TN").astype(float)
            pd_eff = np.mean([partial_spearman_many(Xd_df, gd[m], tnd)["partial_rho"]
                              for m in ("ln_ic50", "auc")], axis=0)
            pc_eff = partial_spearman_many(Xc_df, cd, tn)["partial_rho"].to_numpy()
            rec(drug, "subtype_adjusted", lvl, "replication_r_partial_TN",
                effect_agreement(pd_eff, pc_eff))

        for lvl, r in (("gene", r_gene), ("pathway:Hallmark", r_path)):
            rec(drug, "primary_replication", lvl, "replication_r", r)

    summary = pd.DataFrame(rows)
    summary.to_csv(tables / "robustness_summary.csv", index=False)
    h1 = pd.DataFrame(h1_rows)
    h1.to_csv(tables / "h1_gene_vs_pathway_test.csv", index=False)
    pd.DataFrame(matched_rows).to_csv(tables / "h1_sensitivity_matched_universe.csv",
                                      index=False)
    stab = pd.concat(stab_rows, ignore_index=True)
    stab.to_csv(tables / "biomarker_stability.csv", index=False)
    np.savez_compressed(proc / "h1_bootstrap.npz", **{k: v for k, v in boot_store.items()})
    from .robustness_figures import robustness_figures

    robustness_figures(summary, h1, stab, boot_store, figs)
    return {"summary": summary, "h1": h1, "stability": stab}
