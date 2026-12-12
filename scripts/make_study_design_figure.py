"""Draw Figure 1 (study design schematic) into results/figures/study_design.{png,pdf}.

All counts are copied from the result tables cited in manuscript/results.md;
nothing is computed here.
Run: python scripts/make_study_design_figure.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from drugresponse_omics.visualization import PALETTE, save_figure, set_style

OUT = Path(__file__).resolve().parents[1] / "results" / "figures"

STAGES = [
    ("1  Discovery", PALETTE[0], [
        "GDSC2 r8.5 response",
        "+ Cell Model Passports",
        "  RNA-seq expression",
        "49 breast lines",
        "paclitaxel, epirubicin",
        "LN_IC50 and AUC (co-primary)",
        "5,000 genes; 50 Hallmark sets",
    ]),
    ("2  Locked signatures", PALETTE[3], [
        "top 50 genes per drug",
        "score = mean z(resistance)",
        "    − mean z(sensitivity)",
        "committed before",
        "replication was run",
    ]),
    ("3  Replication in CTRP", PALETTE[2], [
        "CTRP v2 raw replicates",
        "AUC recomputed (full range)",
        "paclitaxel: 34 lines (29 shared)",
        "doxorubicin as anthracycline",
        "proxy: 36 lines (30 shared)",
        "same expression profiles",
    ]),
    ("4  Clinical transport", PALETTE[5], [
        "neoadjuvant cohorts, GPL96",
        "GSE25065: 182 patients",
        "GSE20271: 178 patients",
        "outcome: pCR",
        "ER adjustment;",
        "T/FAC vs FAC interaction",
    ]),
]


def main() -> None:
    set_style()
    fig, ax = plt.subplots(figsize=(11, 4.0))
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 41)
    ax.axis("off")

    w, h, gap, y0 = 21, 26, 4.6, 7
    xs = [1 + i * (w + gap) for i in range(len(STAGES))]
    for x, (title, colour, lines) in zip(xs, STAGES, strict=True):
        ax.add_patch(FancyBboxPatch((x, y0), w, h, boxstyle="round,pad=0.3,rounding_size=1.2",
                                    fc="white", ec=colour, lw=1.8))
        ax.add_patch(FancyBboxPatch((x, y0 + h - 4.2), w, 4.2,
                                    boxstyle="round,pad=0.3,rounding_size=1.2",
                                    fc=colour, ec=colour))
        ax.text(x + w / 2, y0 + h - 2.1, title, ha="center", va="center", color="white",
                fontsize=9.5, fontweight="bold")
        for j, line in enumerate(lines):
            ax.text(x + 1.0, y0 + h - 6.8 - j * 2.75, line, ha="left", va="center", fontsize=8)
    for x in xs[:-1]:
        ax.add_patch(FancyArrowPatch((x + w + 0.6, y0 + h / 2), (x + w + gap - 0.6, y0 + h / 2),
                                     arrowstyle="-|>", mutation_scale=14, color="#444444", lw=1.4))

    # Pre-registration banner across the top
    ax.add_patch(FancyBboxPatch((1, 35.2), xs[-1] + w - 1, 4.4,
                                boxstyle="round,pad=0.3,rounding_size=1.2",
                                fc="#F2F2F2", ec="#BFBFBF"))
    ax.text(1 + (xs[-1] + w - 1) / 2, 37.4,
            "Pre-registered protocol with dated amendment log: every analysis rule "
            "committed before the analysis it governs", ha="center", va="center", fontsize=8.5)

    # Primary hypothesis callout under stage 3
    x3 = xs[2]
    ax.text(x3 + w / 2, 3.2, "Primary test (H1): Δ = r_pathway − r_gene\n"
            "line bootstrap + size-matched random-set null",
            ha="center", va="center", fontsize=8, color=PALETTE[2], fontweight="bold")

    save_figure(fig, OUT, "study_design",
                "counts from cell_line_overlap.csv, clinical_validation.csv and "
                "docs/final_research_protocol.md; schematic, no data plotted")


if __name__ == "__main__":
    main()
