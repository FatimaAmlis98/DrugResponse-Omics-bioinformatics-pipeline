"""Phase 4 figures: volcano plots, signature heatmap, top gene-response scatter plots."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

from .visualization import PALETTE, save_figure, set_style

SUBTYPE_COLOURS = {"Luminal": PALETTE[0], "HER2": PALETTE[3], "TN": PALETTE[5]}
SRC = "GDSC2 r8.5 + CMP rnaseq_all_20250117 (breast, discovery lines)"


def discovery_figures(results, signatures, expr, gresp, subtypes, sym, figs) -> None:
    set_style()
    for drug, tab in results.items():
        _volcano(drug, tab, figs)
    _heatmap(signatures, expr, gresp, subtypes, sym, figs)
    _scatter(results, expr, gresp, subtypes, sym, figs)


def _volcano(drug: str, tab: pd.DataFrame, figs) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), sharey=False)
    for ax, metric, label in ((axes[0], "ln_ic50", "LN_IC50"), (axes[1], "auc", "AUC")):
        rho, p, fdr = tab[f"rho_{metric}"], tab[f"p_value_{metric}"], tab[f"fdr_{metric}"]
        sig = fdr < 0.10
        ax.scatter(rho[~sig], -np.log10(p[~sig]), s=3, color="#B0B0B0", rasterized=True,
                   label=f"FDR ≥ 0.10 (n={int((~sig).sum()):,})")
        ax.scatter(rho[sig & (rho > 0)], -np.log10(p[sig & (rho > 0)]), s=6, color=PALETTE[5],
                   label=f"FDR < 0.10, resistance (n={int((sig & (rho > 0)).sum())})")
        ax.scatter(rho[sig & (rho < 0)], -np.log10(p[sig & (rho < 0)]), s=6, color=PALETTE[0],
                   label=f"FDR < 0.10, sensitivity (n={int((sig & (rho < 0)).sum())})")
        top = p.nsmallest(8).index
        for g in top:
            ax.annotate(tab.loc[g, "hgnc_symbol"], (rho[g], -np.log10(p[g])), fontsize=6,
                        xytext=(2, 2), textcoords="offset points")
        ax.axvline(0, color="k", lw=0.5)
        ax.set_xlabel(f"Spearman ρ (expression vs {label})")
        ax.set_ylabel("−log10 p")
        ax.set_title(f"{drug.capitalize()}: {label} (n={int(tab['n_cell_lines'].iloc[0])} lines)")
        ax.legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2),
                  ncol=1)
    fig.tight_layout()
    save_figure(fig, figs, f"{drug}_volcano", f"{SRC}; {len(tab):,} genes tested; BH-FDR")


def _heatmap(signatures, expr, gresp, subtypes, sym, figs) -> None:
    drugs = list(signatures)
    fig, axes = plt.subplots(1, len(drugs), figsize=(4.0 * len(drugs), 7.6), squeeze=False,
                             gridspec_kw={"wspace": 0.45})
    for ax, drug in zip(axes[0], drugs, strict=True):
        sig, basis = signatures[drug]
        resp = gresp[gresp["drug"] == drug].set_index("model_id")["ln_ic50"].sort_values()
        genes = list(sig.sort_values("score").index)
        z = expr.loc[resp.index, genes]
        z = ((z - z.mean()) / z.std(ddof=0)).T.clip(-2.5, 2.5)
        im = ax.imshow(z.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5,
                       interpolation="nearest")
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels([sym.get(g, g) for g in genes], fontsize=4.5)
        ax.set_xticks([])
        ax.set_xlabel("Lines: sensitive → resistant\n(ordered by LN_IC50)", fontsize=7)
        ax.set_title(f"{drug.capitalize()} signature ({len(genes)} genes)\n"
                     f"basis: {basis}", fontsize=8)
        grp = subtypes.loc[resp.index, "subtype_group"].map(
            {k: i for i, k in enumerate(SUBTYPE_COLOURS)})
        ax2 = ax.inset_axes([0, 1.01, 1, 0.025])
        ax2.imshow(grp.to_numpy()[None, :], aspect="auto",
                   cmap=ListedColormap(list(SUBTYPE_COLOURS.values())), vmin=0,
                   vmax=len(SUBTYPE_COLOURS) - 1)
        ax2.set_axis_off()
    fig.subplots_adjust(right=0.86)
    cb = fig.colorbar(im, cax=fig.add_axes([0.89, 0.35, 0.015, 0.35]))
    cb.set_label("Expression z-score (clipped ±2.5)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in SUBTYPE_COLOURS.values()]
    fig.legend(handles, list(SUBTYPE_COLOURS), title="Subtype (top bar)", loc="upper center",
               ncol=3, frameon=False, bbox_to_anchor=(0.45, 0.06), fontsize=7)
    fig.subplots_adjust(bottom=0.14)
    save_figure(fig, figs, "biomarker_heatmap",
                f"{SRC}; genes ordered by signature score (sensitivity → resistance)")


def _scatter(results, expr, gresp, subtypes, sym, figs) -> None:
    drugs = list(results)
    fig, axes = plt.subplots(len(drugs), 4, figsize=(7.4, 2.0 * len(drugs)), squeeze=False)
    for i, drug in enumerate(drugs):
        tab = results[drug]
        resp = gresp[gresp["drug"] == drug].set_index("model_id")["ln_ic50"]
        top = tab["p_value_ln_ic50"].nsmallest(4).index
        for ax, g in zip(axes[i], top, strict=True):
            for st, col in SUBTYPE_COLOURS.items():
                m = subtypes.loc[resp.index, "subtype_group"] == st
                ax.scatter(expr.loc[resp.index[m], g], resp[m], s=10, color=col, label=st)
            ax.set_title(f"{sym.get(g, g)}\nρ={tab.loc[g, 'rho_ln_ic50']:.2f}, "
                         f"FDR={tab.loc[g, 'fdr_ln_ic50']:.2g}", fontsize=7)
            ax.set_xlabel("log2(TPM+1)", fontsize=7)
        axes[i, 0].set_ylabel(f"{drug.capitalize()}\nLN_IC50", fontsize=8)
    handles = [plt.Line2D([], [], marker="o", ls="", color=c) for c in SUBTYPE_COLOURS.values()]
    fig.legend(handles, list(SUBTYPE_COLOURS), loc="lower center", ncol=3, frameon=False,
               fontsize=7, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("Top four genes by LN_IC50 association p-value per drug "
                 "(points coloured by subtype)", fontsize=9, y=1.01)
    fig.tight_layout()
    save_figure(fig, figs, "gene_response_correlations", SRC)
