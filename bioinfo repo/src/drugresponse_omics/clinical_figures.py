"""Phase 8 figure: AUROC forest plot and signature score by pCR and ER status."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .visualization import PALETTE, save_figure, set_style

SCORE_COL = {"locked_signature": PALETTE[5], "ridge_predicted_ln_ic50": PALETTE[0],
             "proliferation_G2M_negated": PALETTE[2]}
SCORE_LABEL = {"locked_signature": "locked cell-line signature",
               "ridge_predicted_ln_ic50": "ridge comparator (cell-line trained)",
               "proliferation_G2M_negated": "proliferation (G2M) comparator"}


def clinical_figures(res: pd.DataFrame, pdata: pd.DataFrame, figs) -> None:
    set_style()
    r = res[res["auroc"].notna()].copy()
    r["label"] = r["accession"] + " · " + r["drug_signature"] + " · " + r["subset"]
    labels = list(dict.fromkeys(r["label"]))
    fig = plt.figure(figsize=(11, 0.32 * len(labels) + 2.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.5, 1], height_ratios=[1, 1], wspace=0.55)
    ax = fig.add_subplot(gs[:, 0])
    offs = {k: (i - 1) * 0.25 for i, k in enumerate(SCORE_COL)}
    for sname, col in SCORE_COL.items():
        d = r[r["score"] == sname].set_index("label").reindex(labels)
        y = np.arange(len(labels)) + offs[sname]
        ax.errorbar(d["auroc"], y, xerr=[d["auroc"] - d["auroc_ci_low"],
                                         d["auroc_ci_high"] - d["auroc"]],
                    fmt="o", ms=3.5, color=col, capsize=2, lw=0.8, label=SCORE_LABEL[sname])
    ax.axvline(0.5, color="k", lw=0.6, ls="--")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("AUROC for pCR (95 % bootstrap CI); > 0.5 = cell-line resistance direction "
                  "holds", fontsize=7)
    ax.set_title("A. Regimen-level association with pathological complete response",
                 fontsize=8)
    ax.legend(frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.45, -0.07),
              ncol=3)
    for k, (acc, drug) in enumerate((("GSE25065", "paclitaxel"), ("GSE25065", "epirubicin"))):
        ax2 = fig.add_subplot(gs[k, 1])
        d = pdata[(pdata["accession"] == acc) & (pdata["drug"] == drug)
                  & (pdata["subset"] == "all")].dropna(subset=["pcr", "er"])
        groups, names = [], []
        for er, ern in ((1, "ER+"), (0, "ER−")):
            for pcr, pn in ((0, "RD"), (1, "pCR")):
                v = d[(d["er"] == er) & (d["pcr"] == pcr)]["score"]
                groups.append(v.to_numpy())
                names.append(f"{ern}\n{pn}\n(n={len(v)})")
        bp = ax2.boxplot(groups, patch_artist=True, widths=0.6, showfliers=False)
        for patch, c in zip(bp["boxes"], [PALETTE[0], PALETTE[0], PALETTE[5], PALETTE[5]],
                            strict=True):
            patch.set_facecolor(c)
            patch.set_alpha(0.45)
        for i, g in enumerate(groups, start=1):
            ax2.scatter(np.random.default_rng(i).normal(i, 0.06, len(g)), g, s=4,
                        color="#333", alpha=0.6)
        ax2.set_xticks(range(1, 5))
        ax2.set_xticklabels(names, fontsize=6)
        ax2.set_ylabel(f"{drug} signature score", fontsize=7)
        ax2.set_title(f"{'B' if k == 0 else 'C'}. {acc}: {drug} signature by ER and response",
                      fontsize=8)
    save_figure(fig, figs, "clinical_signature_performance",
                "GEO GSE25065, GSE20271 (GPL96, pre-treatment); signatures locked before "
                "clinical data were read (SHA256 080e5a7e…)")
