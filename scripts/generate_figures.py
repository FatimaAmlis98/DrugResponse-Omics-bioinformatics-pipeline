"""Publication figures generated only from result tables in reports/statistical_results/.

Figure 1  Dataset design landscape (what each dataset can support)
Figure 2  Persistence after a drug-free interval: projection by study and treatment
Figure 3  CRC PDX (GSE145356): gene-level persistence and robustness
Figure 4  Clonal composition and selection vs within-lineage decomposition
Figure 5  Hallmark pathway persistence across studies

Writes reports/figures/fig*.png|pdf and appends provenance records.
"""

from __future__ import annotations

import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from drug_memory_atlas.config import PROCESSED_DIR, REPORTS_DIR
from drug_memory_atlas.provenance import ProvenanceRecord, append_record
from drug_memory_atlas.visualization import style

RES = REPORTS_DIR / "statistical_results"
OUT = REPORTS_DIR / "figures"
LEDGER = PROCESSED_DIR / "provenance.jsonl"


def fig1_design():
    # Values transcribed from reports/data_audit/dataset_manifest.csv (verified audit); 1 yes, 0.5 partial, 0 no.
    cols = ["Drug-free\ninterval", "Untreated\nreference", "Biological\nreplicates", "Lineage\nbarcodes", "Single-cell"]
    rows = {
        "GSE145356 · CRC PDX (Tier 2)": [1, 1, 1, 0, 0],
        "Oliveira 2025 · CRC organoids (Tier 3)": [1, 1, 0, 1, 1],
        "GSE279162 · melanoma line (Tier 1)": [0.5, 1, 0, 1, 1],
        "GSE253739 · melanoma line (exploratory)": [0.5, 0, 0, 1, 1],
        "GSE150949 · NSCLC PC9 (exploratory)": [0, 1, 0, 1, 1],
        "GSE299589/711 · melanoma PDX (exploratory)": [0, 1, 0.5, 1, 1],
        "GSE142119 · glioblastoma (exploratory)": [0, 0.5, 0, 1, 1],
        "GSE155342 · HER2+ breast (exploratory)": [0, 1, 0.5, 0, 0],
        "GSE161298 · melanoma line (excluded)": [0, 1, 1, 0, 0],
    }
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    ax.grid(False)
    for i, vals in enumerate(rows.values()):
        y = len(rows) - 1 - i
        for j, v in enumerate(vals):
            if v == 1:
                ax.scatter(j, y, s=60, color=style.INK_2, zorder=3)
            elif v == 0.5:
                ax.scatter(j, y, s=60, facecolor=style.SURFACE, edgecolor=style.INK_2, linewidth=1.2, zorder=3)
                ax.scatter(j, y, s=14, color=style.INK_2, zorder=4)
            else:
                ax.scatter(j, y, s=60, facecolor=style.SURFACE, edgecolor=style.AXIS, linewidth=0.8, zorder=3)
    ax.set_yticks(range(len(rows)), list(rows)[::-1])
    ax.set_xticks(range(len(cols)), cols)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.axhline(len(rows) - 4.5, color=style.AXIS, linewidth=0.8)
    ax.set_xlim(-0.6, len(cols) - 0.4)
    ax.set_title(
        "Filled = yes  ·  ring with dot = partial  ·  empty = no  ·  rows above the rule are analysed",
        loc="left",
        color=style.MUTED,
        fontsize=7,
        pad=34,
    )
    return fig


def persistence_rows() -> pd.DataFrame:
    rows = []
    r = pd.read_csv(RES / "GSE145356" / "reversibility_summary.csv").set_index("metric").loc["projection"]
    sens = pd.read_csv(RES / "GSE145356" / "sensitivity.csv")
    neg = sens.loc[sens.setting.str.startswith("negative control"), "projection"].iloc[0]
    rows.append(
        dict(
            model="CRC PDX (bulk, n=3)",
            series="CPT-11 (irinotecan)",
            est=r.estimate,
            lo=r.ci_low,
            hi=r.ci_high,
            neg=neg,
        )
    )
    for sub, model in [
        ("", "CRC organoid MSS (Exp 1, 2-wk holiday)"),
        ("MSS_batch2", "CRC organoid MSS (Exp 2, 3-wk)"),
        ("MSI", "CRC organoid MSI (Exp 2, 3-wk)"),
    ]:
        p = pd.read_csv(RES / "Oliveira2025" / sub / "persistence_by_drug.csv")
        for _, x in p.iterrows():
            rows.append(
                dict(
                    model=model,
                    series=str(x.drug)
                    .replace("AZD", "capivasertib")
                    .replace("KU", "KU-0063794")
                    .replace("MK", "MK-2206"),
                    est=x.projection,
                    lo=x.projection_ci_low,
                    hi=x.projection_ci_high,
                    neg=x.negative_control_projection,
                )
            )
    return pd.DataFrame(rows)


def fig2_persistence():
    df = persistence_rows()
    color = {
        m: style.SERIES[0] if "PDX" in m else style.SERIES[1] if "MSS" in m else style.SERIES[2]
        for m in df.model.unique()
    }
    fig, ax = plt.subplots(figsize=(6.2, 5.0))
    y = 0
    yt, yl = [], []
    for model, sub in df.groupby("model", sort=False):
        ax.text(-0.17, y - 0.2, model, fontsize=7.5, color=style.INK, fontweight="bold", va="bottom")
        y -= 1
        for _, r in sub.iterrows():
            ax.plot([r.lo, r.hi], [y, y], color=color[model], linewidth=2, solid_capstyle="round")
            ax.scatter(r.est, y, s=36, color=color[model], edgecolor=style.SURFACE, linewidth=1.5, zorder=3)
            ax.scatter(r.neg, y, marker="|", s=40, color=style.MUTED, zorder=2)
            ax.text(1.03, y, f"{r.est:.2f}", va="center", fontsize=7, color=style.INK_2)
            yt.append(y)
            yl.append(r.series)
            y -= 1
        y -= 0.6
    ax.set_yticks(yt, yl)
    ax.axvline(0, color=style.AXIS, linewidth=0.8)
    ax.set_xlim(-0.18, 1.1)
    ax.set_xlabel("Share of the on-treatment signature still present after the drug-free interval (projection)")
    ax.grid(axis="y", visible=False)
    ax.scatter([], [], marker="|", color=style.MUTED, label="negative control (random split of reference)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=1)
    return fig


def fig3_pdx():
    g = pd.read_csv(RES / "GSE145356" / "persistence_genes.csv", index_col=0)
    g = g[g.persistence_ratio.notna()]
    sens = pd.read_csv(RES / "GSE145356" / "sensitivity.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.2), gridspec_kw={"width_ratios": [1.2, 1]})
    pers = g.withdrawal_significant_same_sign
    a.scatter(
        g.beta_treat[~pers],
        g.beta_wd[~pers],
        s=3,
        color=style.NEUTRAL,
        alpha=0.6,
        linewidth=0,
        label=f"not persistent (n={int((~pers).sum()):,})",
    )
    a.scatter(
        g.beta_treat[pers],
        g.beta_wd[pers],
        s=6,
        color=style.SERIES[0],
        linewidth=0,
        label=f"persistent: FDR<0.05 after regrowth, same sign (n={int(pers.sum())})",
    )
    lim = np.nanpercentile(np.abs(g.beta_treat), 99.5)
    a.plot([-lim, lim], [-lim, lim], color=style.MUTED, linewidth=0.8, linestyle="--", label="y = x (full persistence)")
    a.axhline(0, color=style.AXIS, linewidth=0.8)
    a.set_xlim(-lim, lim)
    a.set_ylim(-lim, lim)
    a.set_xlabel("log2FC on CPT-11 (DTP vs vehicle)")
    a.set_ylabel("log2FC after regrowth (vs vehicle)")
    a.legend(loc="lower right", fontsize=6, markerscale=2)
    a.set_title("A  Treatment-responsive genes (n=3,889)", loc="left")
    order = ["primary", "thresholds", "split_sample", "leave_one_out", "reference", "other_arm"]
    labels = {
        "primary": "primary",
        "thresholds": "gene-selection thresholds",
        "split_sample": "split-sample selection",
        "leave_one_out": "leave one tumour out",
        "reference": "pooled vehicle",
        "other_arm": "other arms / control",
    }
    for i, k in enumerate(order):
        s = sens[sens.analysis == k]
        for _, r in s.iterrows():
            neg = r.setting.startswith("negative")
            b.scatter(
                r.projection,
                -i,
                s=18,
                color=style.MUTED if neg else style.SERIES[0],
                marker="x" if neg else "o",
                zorder=3,
            )
            if k == "other_arm":
                short = (
                    "vehicle vs vehicle"
                    if neg
                    else ("FOLFIRI regrowth" if "FOLFIRI" in r.setting else "CPT-11 resistant")
                )
                b.annotate(
                    short,
                    (r.projection, -i),
                    xytext=(0, 6 if r.projection < 0.3 else -11),
                    textcoords="offset points",
                    ha="center",
                    fontsize=6,
                    color=style.INK_2,
                )
    b.set_yticks([-i for i in range(len(order))], [labels[k] for k in order])
    b.axvline(0, color=style.AXIS, linewidth=0.8)
    b.set_xlabel("Projection")
    b.set_title("B  Sensitivity of the projection", loc="left")
    b.grid(axis="y", visible=False)
    fig.tight_layout()
    return fig


def fig4_lineage():
    rows = []
    d = pd.read_csv(RES / "GSE279162" / "decomposition_summary.csv")
    for _, r in d.iterrows():
        name = "untreated lane vs lanes (control)" if r.comparison.startswith("NEG") else r.comparison
        rows.append(
            dict(
                group="Melanoma GSE279162 (vs untreated)",
                label=name,
                sel=r.share_selection,
                lo=r.get("share_selection_ci_low"),
                hi=r.get("share_selection_ci_high"),
            )
        )
    o = pd.read_csv(RES / "Oliveira2025" / "decomposition_summary.csv")
    for _, r in o[o.comparison.str.contains("expansion")].iterrows():
        rows.append(
            dict(
                group="CRC organoid MSS Exp 1 (parental -> after holiday)",
                label=str(r.drug).replace("AZD", "capivasertib").replace("KU", "KU-0063794").replace("MK", "MK-2206"),
                sel=r.share_selection,
                lo=np.nan,
                hi=np.nan,
            )
        )
    seq = RES / "GSE253739" / "decomposition_summary.csv"
    if seq.exists():
        s = pd.read_csv(seq)
        for _, r in s.iterrows():
            rows.append(
                dict(
                    group="Melanoma GSE253739 (round 1 -> round 2)",
                    label=f"{r['first']} -> {r['second']}",
                    sel=r.get("share_selection", np.nan),
                    lo=r.get("share_selection_int_low", np.nan),
                    hi=r.get("share_selection_int_high", np.nan),
                )
            )
    df = pd.DataFrame(rows)
    colors = dict(zip(df.group.unique(), style.SERIES, strict=False))
    fig, ax = plt.subplots(figsize=(6.2, 0.22 * len(df) + 1.6))
    y, yt, yl = 0, [], []
    for grp, sub in df.groupby("group", sort=False):
        ax.text(-0.38, y - 0.2, grp, fontsize=7.5, fontweight="bold", color=style.INK, va="bottom")
        y -= 1
        for _, r in sub.iterrows():
            if np.isfinite(r.lo) and np.isfinite(r.hi):
                ax.plot([r.lo, r.hi], [y, y], color=colors[grp], linewidth=2, alpha=0.45, solid_capstyle="round")
            ax.scatter(r.sel, y, s=30, color=colors[grp], edgecolor=style.SURFACE, linewidth=1.2, zorder=3)
            ax.text(1.02, y, f"{r.sel:+.2f}", va="center", fontsize=6.5, color=style.INK_2)
            yt.append(y)
            yl.append(r.label)
            y -= 1
        y -= 0.6
    ax.set_yticks(yt, yl)
    ax.axvline(0, color=style.AXIS, linewidth=0.8)
    ax.set_xlim(-0.4, 1.0)
    ax.set_xlabel("Share of the expression shift explained by clonal selection (rest: within-lineage + remainder)")
    ax.grid(axis="y", visible=False)
    ax.set_title(
        "Intervals: clone resampling (dependence on dominant clones), not biological CIs",
        loc="right",
        fontsize=6,
        color=style.MUTED,
        pad=14,
    )
    return fig


def fig5_pathways():
    pdx = pd.read_csv(RES / "pathways" / "gsea_PDX_CPT11.csv", index_col=0)
    ev = pd.read_csv(RES / "pathways" / "pathway_evidence_levels.csv").set_index("pathway")
    cols = {"PDX CPT-11\non drug": ("PDX_CPT11", "nes_treat"), "PDX CPT-11\nregrowth": ("PDX_CPT11", "nes_wd")}
    for d, lab in [("Trametinib", "trametinib"), ("MK", "MK-2206"), ("AZD", "capivasertib"), ("KU", "KU-0063794")]:
        cols[f"Org. {lab}\non drug"] = (f"Organoid_{d}", "nes_treat")
        cols[f"Org. {lab}\nholiday"] = (f"Organoid_{d}", "nes_wd")
    cols["Melanoma\ncisplatin wd"] = ("Melanoma_Cisplatin", "nes_wd")
    cols["Melanoma\ndoxorubicin wd"] = ("Melanoma_Doxorubicin", "nes_wd")
    tables = {}
    mat = pd.DataFrame(index=pdx.index)
    fdr = pd.DataFrame(index=pdx.index)
    for c, (t, k) in cols.items():
        tables.setdefault(t, pd.read_csv(RES / "pathways" / f"gsea_{t}.csv", index_col=0))
        mat[c] = tables[t][k]
        fdr[c] = tables[t][k.replace("nes", "fdr")]
    keep = ev.index[ev.evidence_level.isin(["E4", "E3", "E2"])]
    keep = [p for p in mat.index if p in keep]
    keep = sorted(keep, key=lambda p: (ev.loc[p, "evidence_level"] != "E4", -abs(mat.loc[p].iloc[1])))
    m = mat.loc[keep]
    f = fdr.loc[keep]
    fig, ax = plt.subplots(figsize=(7.2, 0.2 * len(m) + 1.8))
    ax.grid(False)
    im = ax.imshow(m.to_numpy(dtype=float), cmap=style.diverging_cmap(), vmin=-3, vmax=3, aspect="auto")
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            if f.iat[i, j] < 0.05:
                ax.scatter(j, i, s=4, color=style.INK, zorder=3)
    ax.set_xticks(range(m.shape[1]), [c.replace("\n", " ") for c in m.columns], fontsize=6)

    ax.xaxis.tick_top()
    for tick in ax.xaxis.get_major_ticks():  # labels drawn at the top are label2
        tick.label2.set_rotation(40)
        tick.label2.set_horizontalalignment("left")
        tick.label2.set_rotation_mode("anchor")
    ylabels = [f"{p.replace('HALLMARK_', '').replace('_', ' ').lower()}  [{ev.loc[p, 'evidence_level']}]" for p in keep]
    ax.set_yticks(range(len(keep)), ylabels, fontsize=6.5)
    for lab in ax.get_yticklabels():
        if "[E4]" in lab.get_text():
            lab.set_fontweight("bold")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label("GSEA normalised enrichment score")
    cb.outline.set_visible(False)
    ax.set_xlabel("dot: FDR < 0.05", color=style.MUTED, fontsize=6.5)
    return fig


def main() -> int:
    style.apply()
    written = []
    for name, fn in [
        ("fig1_design_landscape", fig1_design),
        ("fig2_persistence", fig2_persistence),
        ("fig3_pdx_persistence", fig3_pdx),
        ("fig4_lineage_decomposition", fig4_lineage),
        ("fig5_pathway_persistence", fig5_pathways),
    ]:
        paths = style.save(fn(), OUT, name)
        written += paths
        print("wrote", *[p.name for p in paths])
    for p in written:
        append_record(
            ProvenanceRecord.for_file(
                p, inputs=[str(RES)], step="generate_figures", parameters={"script": "scripts/generate_figures.py"}
            ),
            LEDGER,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
