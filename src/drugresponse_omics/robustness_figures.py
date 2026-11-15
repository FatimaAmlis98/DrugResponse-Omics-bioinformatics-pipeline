"""Phase 7 figures: robustness panel and gene-vs-pathway reproducibility (H1)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .visualization import PALETTE, save_figure, set_style

SRC = ("GDSC2 r8.5 discovery (49 lines) vs CTRP v2 (AUC computed here); CMP RNA-seq; "
       "MSigDB 2026.2 Hallmark")


def robustness_figures(summary: pd.DataFrame, h1: pd.DataFrame, stab: pd.DataFrame,
                       boots: dict, figs) -> None:
    set_style()
    _h1_figure(h1, boots, figs)
    _robustness_figure(summary, stab, figs)


def _h1_figure(h1, boots, figs) -> None:
    drugs = list(h1["drug"])
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2))
    ax = axes[0]
    for i, d in enumerate(drugs):
        r = h1[h1["drug"] == d].iloc[0]
        for j, (lab, val, lo, hi) in enumerate((
                ("gene", r["r_gene"], r["r_gene_ci_low"], r["r_gene_ci_high"]),
                ("Hallmark", r["r_pathway_hallmark"], r["r_path_ci_low"], r["r_path_ci_high"]))):
            x = i + (j - 0.5) * 0.3
            ax.errorbar(x, val, yerr=[[val - lo], [hi - val]], fmt="o", color=PALETTE[j * 3],
                        capsize=3, label=lab if i == 0 else None)
        ax.hlines(r["null_r_random_sets_q95"], i - 0.3, i + 0.3, colors="#777", ls=":",
                  label="random-set null, 95th pct" if i == 0 else None)
    ax.set_xticks(range(len(drugs)))
    ax.set_xticklabels([f"{d}\n(n={int(h1.loc[h1.drug == d, 'n_ctrp_lines'].iloc[0])} CTRP)"
                        for d in drugs], fontsize=7)
    ax.set_ylabel("Replication r (discovery vs CTRP effects)")
    ax.set_title("A. Reproducibility by level (95 % bootstrap CI)", fontsize=8)
    ax.axhline(0, color="k", lw=0.5)
    ax.legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2),
              ncol=3)
    ax.set_ylim(-0.4, 1)
    ax = axes[1]
    for i, d in enumerate(drugs):
        b = boots[d][:, 2]
        b = b[np.isfinite(b)]
        ax.hist(b, bins=40, alpha=0.55, color=PALETTE[i * 5 % 8], label=d)
        ax.axvline(h1.loc[h1.drug == d, "delta"].iloc[0], color=PALETTE[i * 5 % 8], lw=1.5)
    ax.axvline(0, color="k", lw=0.6, ls="--")
    ax.set_xlabel("Δ = r_pathway − r_gene (bootstrap)")
    ax.set_ylabel("Resamples")
    ax.set_title("B. H1 test: Δ > 0 would favour pathways", fontsize=8)
    ax.legend(frameon=False, fontsize=6)
    fig.tight_layout()
    save_figure(fig, figs, "gene_vs_pathway_reproducibility",
                SRC + "; 2,000 line bootstraps; 200 size-matched random-set draws")


def _robustness_figure(summary, stab, figs) -> None:
    drugs = list(summary["drug"].unique())
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 4.0))
    # A: stability score distributions
    ax = axes[0]
    data, labels, cols, nulls = [], [], [], []
    for d in drugs:
        for lvl, sub in (("genes (all)", stab[(stab.drug == d) & (stab.level == "gene")]),
                         ("signature", stab[(stab.drug == d) & stab.in_locked_signature]),
                         ("Hallmark", stab[(stab.drug == d)
                                           & (stab.level == "pathway:Hallmark")])):
            data.append(sub["stability_score"].to_numpy())
            lv = "pathway:Hallmark" if lvl == "Hallmark" else "gene"
            q = summary[(summary.drug == d) & (summary.analysis == "stability")
                        & (summary.level == lv) & (summary.metric == "permutation_null_q95")]
            nulls.append(float(q["value"].iloc[0]) if len(q) else np.nan)
            labels.append(f"{d[:4]}\n{lvl}")
            cols.append(PALETTE[["genes (all)", "signature", "Hallmark"].index(lvl)])
    bp = ax.boxplot(data, patch_artist=True, widths=0.6, showfliers=False)
    for patch, c in zip(bp["boxes"], cols, strict=True):
        patch.set_facecolor(c)
        patch.set_alpha(0.6)
    for k, q in enumerate(nulls, start=1):
        ax.hlines(q, k - 0.35, k + 0.35, colors="k", linestyles=":", lw=1)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels(labels, fontsize=6, rotation=45, ha="right")
    ax.set_ylabel("Stability score (1,000 bootstraps)")
    ax.set_title("A. Feature stability\n(dotted: permutation-null 95th percentile)", fontsize=8)
    # B: replication r under perturbations (gene vs Hallmark)
    ax = axes[1]
    keys = [("primary_replication", "replication_r", "primary"),
            ("response_metric", "replication_r_using_lnic50_only", "LN_IC50 only"),
            ("response_metric", "replication_r_using_auc_only", "AUC only"),
            ("response_metric", "replication_r_ctrp_shared_range_auc", "CTRP shared range"),
            ("alternative_method_pearson", "replication_r", "Pearson"),
            ("subtype_adjusted", "replication_r_partial_TN", "TN-adjusted"),
            ("subtype_TN_only", "replication_r", "TN only"),
            ("subtype_non_TN", "replication_r", "non-TN only")]
    y = np.arange(len(keys))
    for i, d in enumerate(drugs):
        for j, lvl in enumerate(("gene", "pathway:Hallmark")):
            vals = []
            for a, m, _ in keys:
                v = summary[(summary.drug == d) & (summary.analysis == a)
                            & (summary.metric == m) & (summary.level == lvl)]["value"]
                vals.append(float(v.iloc[0]) if len(v) else np.nan)
            ax.scatter(vals, y + (i - 0.5) * 0.3, marker="o" if j == 0 else "s",
                       color=PALETTE[i * 5 % 8], facecolors="none" if j else None, s=18,
                       label=f"{d}, {'gene' if j == 0 else 'Hallmark'}")
    ax.set_yticks(y)
    ax.set_yticklabels([k[2] for k in keys], fontsize=7)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel("Replication r (discovery vs CTRP)")
    ax.set_title("B. Replication under perturbations", fontsize=8)
    ax.legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.4, -0.18),
              ncol=2)
    ax.invert_yaxis()
    # C: leave-one-out + filter Jaccard
    ax = axes[2]
    items = [("leave_one_line_out", "median_jaccard_top", "gene", "LOO median (top 50)"),
             ("leave_one_line_out", "min_jaccard_top", "gene", "LOO min (top 50)"),
             ("leave_one_line_out", "median_jaccard_top", "pathway:Hallmark",
              "LOO median (top 10 Hallmark)"),
             ("leave_one_line_out", "min_jaccard_top", "pathway:Hallmark",
              "LOO min (top 10 Hallmark)"),
             ("expression_filter", "jaccard_top50_vs_locked[expr>=10%]", "gene", "filter ≥10 %"),
             ("expression_filter", "jaccard_top50_vs_locked[expr>=30%]", "gene", "filter ≥30 %"),
             ("expression_filter", "jaccard_top50_vs_locked[no_variance_filter]", "gene",
              "no variance filter"),
             ("alternative_method_pearson", "jaccard_top50_vs_locked", "gene", "Pearson")]
    y = np.arange(len(items))
    for i, d in enumerate(drugs):
        vals = []
        for a, m, lvl, _ in items:
            v = summary[(summary.drug == d) & (summary.analysis == a) & (summary.metric == m)
                        & (summary.level == lvl)]["value"]
            vals.append(float(v.iloc[0]) if len(v) else np.nan)
        ax.barh(y + (i - 0.5) * 0.38, vals, 0.38, color=PALETTE[i * 5 % 8], label=d)
    ax.set_yticks(y)
    ax.set_yticklabels([k[3] for k in items], fontsize=7)
    ax.set_xlabel("Jaccard overlap with full-data / locked top features")
    ax.set_xlim(0, 1)
    ax.set_title("C. Top-feature overlap", fontsize=8)
    ax.legend(frameon=False, fontsize=6)
    ax.invert_yaxis()
    fig.tight_layout()
    save_figure(fig, figs, "robustness_analysis", SRC)
