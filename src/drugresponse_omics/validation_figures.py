"""Phase 6 figures: discovery-vs-CTRP effect scatter plots and summary comparison."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from .visualization import PALETTE, save_figure, set_style

SRC = ("Discovery: GDSC2 r8.5 (49 breast lines); replication: CTRP v2 raw replicates "
       "(AUC computed here); expression CMP rnaseq_all_20250117")


def validation_figures(genes, paths, sigs, expr, locked, cresp, figs) -> None:
    from .validation import signature_score

    set_style()
    drugs = list(genes["drug"].unique())
    prim = {"ctrp_outcome": "auc_full", "line_set": "all_ctrp"}

    def sel(df):
        return df[(df["ctrp_outcome"] == prim["ctrp_outcome"])
                  & (df["line_set"] == prim["line_set"])]

    # ---- scatter: gene and Hallmark pathway effects
    fig, axes = plt.subplots(len(drugs), 3, figsize=(10.2, 3.2 * len(drugs)), squeeze=False)
    for i, drug in enumerate(drugs):
        g = sel(genes[genes["drug"] == drug])
        p = sel(paths[(paths["drug"] == drug) & (paths["collection"] == "Hallmark")])
        rel = g["relation"].iloc[0]
        comp = g["ctrp_compound"].iloc[0]
        n = int(g["n_lines"].iloc[0])
        ax = axes[i, 0]
        ax.scatter(g["discovery_effect"], g["rho"], s=3, color="#B8B8B8", rasterized=True,
                   label="5,000 tested genes")
        s = g[g["discovery_supported"]]
        ax.scatter(s["discovery_effect"], s["rho"], s=12, color=PALETTE[5],
                   label="locked signature genes")
        r = stats.spearmanr(g["discovery_effect"], g["rho"]).statistic
        ax.set_title(f"{drug.capitalize()} genes (r = {r:.2f})\nCTRP {comp}, n = {n}",
                     fontsize=8)
        ax.set_xlabel("Discovery effect (GDSC2 mean ρ)")
        ax.set_ylabel("CTRP ρ (AUC)")
        ax.legend(frameon=False, fontsize=6, loc="upper left")
        ax = axes[i, 1]
        ax.scatter(p["discovery_effect"], p["rho"], s=16, color=PALETTE[0])
        sp = p[p["discovery_supported"]]
        ax.scatter(sp["discovery_effect"], sp["rho"], s=30, facecolors="none", edgecolors="k",
                   label="discovery-supported")
        for _, row in p.reindex(p["discovery_effect"].abs().nlargest(4).index).iterrows():
            ax.annotate(row["pathway"].replace("HALLMARK_", "").lower(),
                        (row["discovery_effect"], row["rho"]), fontsize=5.5,
                        xytext=(2, 2), textcoords="offset points")
        r2 = stats.spearmanr(p["discovery_effect"], p["rho"]).statistic
        ax.set_title(f"{drug.capitalize()} Hallmark scores (r = {r2:.2f})", fontsize=8)
        ax.set_xlabel("Discovery effect (GDSC2 mean ρ)")
        ax.set_ylabel("CTRP ρ (AUC)")
        ax.legend(frameon=False, fontsize=6, loc="upper left")
        for a in axes[i, :2]:
            a.axhline(0, color="k", lw=0.4)
            a.axvline(0, color="k", lw=0.4)
        # signature score vs CTRP AUC
        ax = axes[i, 2]
        c = cresp[cresp["drug"] == drug].set_index("model_id")["auc_full"].dropna()
        sc = signature_score(expr.loc[c.index], locked[locked["drug"] == drug])
        sr = sel(sigs[sigs["drug"] == drug])
        ax.scatter(sc, c, s=14, color=PALETTE[2])
        ax.set_xlabel("Locked signature score")
        ax.set_ylabel(f"CTRP {comp} AUC")
        rho = float(sr["signature_rho"].iloc[0])
        p1 = float(sr["signature_p_one_sided"].iloc[0])
        ax.set_title(f"Signature vs CTRP (ρ = {rho:.2f}, one-sided p = {p1:.2g})", fontsize=8)
        if "cross-compound" in rel:
            axes[i, 0].text(0.99, 0.02, "within-class,\ncross-compound", ha="right",
                            va="bottom", transform=axes[i, 0].transAxes, fontsize=6,
                            color="#555")
    fig.tight_layout()
    save_figure(fig, figs, "biomarker_replication_scatter", SRC)


def comparison_figure(summary: pd.DataFrame, figs) -> None:
    set_style()
    d = summary[(summary["ctrp_outcome"] == "auc_full") & summary["level"].ne("all")]
    levels = ["gene", "pathway:Hallmark", "pathway:Reactome", "pathway:GO:BP"]
    drugs = list(d["drug"].unique())
    sets = ["all_ctrp", "shared"]
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.2))
    width = 0.18
    for ax, metric, ylab in ((axes[0], "spearman_r_effects", "Spearman r (discovery vs CTRP "
                                                               "effects, all features)"),
                             (axes[1], "supported_frac_concordant",
                              "Sign concordance (supported features)")):
        x = np.arange(len(drugs) * len(sets))
        for k, lev in enumerate(levels):
            vals = []
            for drug in drugs:
                for s in sets:
                    v = d[(d["drug"] == drug) & (d["line_set"] == s) & (d["level"] == lev)]
                    vals.append(float(v[metric].iloc[0]) if len(v) else np.nan)
            ax.bar(x + (k - 1.5) * width, vals, width, color=PALETTE[k],
                   label=lev.replace("pathway:", ""))
        ax.set_xticks(x)
        ax.set_xticklabels([f"{dr}\n{s}" for dr in drugs for s in sets], fontsize=7)
        ax.set_ylabel(ylab, fontsize=7)
        ax.axhline(0.5 if "frac" in metric else 0, color="k", lw=0.5, ls="--")
    axes[0].legend(frameon=False, fontsize=6, ncol=4, loc="upper center",
                   bbox_to_anchor=(1.1, -0.22))
    fig.suptitle("Discovery (GDSC2) vs replication (CTRP, full-range AUC): gene vs pathway "
                 "level", fontsize=9)
    fig.tight_layout()
    save_figure(fig, figs, "discovery_validation_comparison",
                SRC + "; point estimates only — inference on Δ in Phase 7")
