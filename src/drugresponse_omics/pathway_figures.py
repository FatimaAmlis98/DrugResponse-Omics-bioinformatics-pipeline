"""Phase 5 figures: per-drug pathway dot plots and cross-drug / adjustment comparison."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .visualization import PALETTE, save_figure, set_style

SRC = ("GDSC2 r8.5 + CMP rnaseq_all_20250117 (49 breast lines); MSigDB 2026.2.Hs; "
       "GSEApy prerank, 1,000 permutations")


def _short(name: str) -> str:
    for p in ("HALLMARK_", "REACTOME_", "GOBP_"):
        name = name.replace(p, "")
    name = name.replace("_", " ").lower()
    return name if len(name) <= 38 else name[:36] + "…"


def pathway_figures(pre: pd.DataFrame, ss: pd.DataFrame, figs) -> None:
    set_style()
    for drug in pre["drug"].unique():
        _dotplot(pre[(pre["drug"] == drug) & (pre["ranking"] == "primary")], drug, figs)
    _comparison(pre, ss, figs)


def _dotplot(d: pd.DataFrame, drug: str, figs) -> None:
    colls = ["Hallmark", "Reactome", "GO:BP"]
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.6), gridspec_kw={"wspace": 1.25})
    for ax, coll in zip(axes, colls, strict=True):
        x = d[d["collection"] == coll].sort_values("nom_p").head(12)
        x = x.sort_values("NES")
        y = np.arange(len(x))
        sizes = 15 + 60 * x["set_size_tested"] / x["set_size_tested"].max()
        sc = ax.scatter(x["NES"], y, s=sizes, c=-np.log10(x["fdr"].clip(lower=1e-3)),
                        cmap="viridis", vmin=0, vmax=3, edgecolors=np.where(x["fdr"] < 0.25,
                                                                           "k", "none"))
        ax.set_yticks(y)
        ax.set_yticklabels([_short(p) for p in x["pathway"]], fontsize=6.5)
        ax.axvline(0, color="k", lw=0.5)
        ax.set_xlabel("NES (+ = enriched among resistance-associated genes)", fontsize=7)
        n25 = int((d.loc[d["collection"] == coll, "fdr"] < 0.25).sum())
        ax.set_title(f"{coll}: top 12 by p\n({n25} sets FDR < 0.25)", fontsize=8)
    cb = fig.colorbar(sc, ax=axes.tolist(), fraction=0.02, pad=0.02)
    cb.set_label("−log10 FDR (black edge: FDR < 0.25)", fontsize=7)
    fig.suptitle(f"{drug.capitalize()}: GSEA prerank on gene score "
                 "mean(ρ LN_IC50, ρ AUC); dot size = genes tested", fontsize=9, y=1.0)
    save_figure(fig, figs, f"{drug}_pathway_dotplot", SRC)


def _comparison(pre: pd.DataFrame, ss: pd.DataFrame, figs) -> None:
    h = pre[pre["collection"] == "Hallmark"]
    drugs = list(h["drug"].unique())
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4))
    # A: paclitaxel vs epirubicin NES (primary)
    a = h[h["ranking"] == "primary"].pivot_table(index="pathway", columns="drug", values="NES")
    ax = axes[0]
    ax.scatter(a[drugs[0]], a[drugs[1]], s=12, color=PALETTE[0])
    r = a[drugs].corr(method="spearman").iloc[0, 1]
    n_sets = int(a[drugs].dropna().shape[0])  # sets tested for both drugs (size filter applies)
    for p in a[drugs].abs().sum(axis=1).nlargest(6).index:
        ax.annotate(_short(p), (a.loc[p, drugs[0]], a.loc[p, drugs[1]]), fontsize=5.5,
                    xytext=(2, 2), textcoords="offset points")
    ax.axhline(0, color="k", lw=0.4)
    ax.axvline(0, color="k", lw=0.4)
    ax.set_xlabel(f"NES {drugs[0]}")
    ax.set_ylabel(f"NES {drugs[1]}")
    ax.set_title(f"A. Hallmark NES across drugs\n(Spearman ρ = {r:.2f}, {n_sets} sets)", fontsize=8)
    # B: primary vs TN-adjusted NES per drug
    ax = axes[1]
    for i, drug in enumerate(drugs):
        b = h[h["drug"] == drug].pivot_table(index="pathway", columns="ranking", values="NES")
        rr = b[["primary", "tn_adjusted"]].corr(method="spearman").iloc[0, 1]
        ax.scatter(b["primary"], b["tn_adjusted"], s=12, color=PALETTE[i * 5 % 8],
                   label=f"{drug} (ρ = {rr:.2f})")
    lim = [-3, 3]
    ax.plot(lim, lim, color="#888", lw=0.6, ls="--")
    ax.set_xlabel("NES, primary ranking")
    ax.set_ylabel("NES, TN-adjusted ranking")
    ax.set_title("B. Effect of subtype adjustment\n(Hallmark)", fontsize=8)
    ax.legend(frameon=False, fontsize=6)
    # C: single-sample pathway rho (LN_IC50) per drug, Hallmark
    ax = axes[2]
    c = ss[(ss["collection"] == "Hallmark") & (ss["metric"] == "ln_ic50")].pivot_table(
        index="pathway", columns="drug", values="rho")
    ax.scatter(c[drugs[0]], c[drugs[1]], s=12, color=PALETTE[2])
    r2 = c[drugs].corr(method="spearman").iloc[0, 1]
    for p in c[drugs].abs().sum(axis=1).nlargest(4).index:
        ax.annotate(_short(p), (c.loc[p, drugs[0]], c.loc[p, drugs[1]]), fontsize=5.5,
                    xytext=(2, 2), textcoords="offset points")
    ax.axhline(0, color="k", lw=0.4)
    ax.axvline(0, color="k", lw=0.4)
    ax.set_xlabel(f"Single-sample score ρ vs LN_IC50, {drugs[0]}")
    ax.set_ylabel(f"ρ, {drugs[1]}")
    ax.set_title(f"C. Single-sample Hallmark scores\n(Spearman ρ = {r2:.2f})", fontsize=8)
    fig.tight_layout()
    save_figure(fig, figs, "pathway_comparison", SRC)
