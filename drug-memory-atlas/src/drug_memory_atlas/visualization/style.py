"""Shared figure style: validated reference palette (light mode), thin marks, recessive axes.

Categorical slots 1-3 pass all-pairs CVD and normal-vision checks (validate_palette.js); slot 3
(aqua) is below 3:1 contrast on the surface, so charts using it carry direct labels.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a"]  # blue, orange, aqua (fixed order)
NEUTRAL = "#c3c2b7"
# diverging blue <-> gray <-> red
DIVERGING = ["#184f95", "#3987e5", "#9ec5f4", "#f0efec", "#f2a3a2", "#e34948", "#a32a29"]


def apply() -> None:
    mpl.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "axes.edgecolor": AXIS,
            "axes.labelcolor": INK_2,
            "axes.titlecolor": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.5,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "xtick.labelcolor": INK_2,
            "ytick.labelcolor": INK_2,
            "legend.frameon": False,
            "legend.fontsize": 7,
            "lines.linewidth": 1.5,
            "pdf.fonttype": 42,
        }
    )


def diverging_cmap():
    return mpl.colors.LinearSegmentedColormap.from_list("blue_gray_red", DIVERGING)


def save(fig, out_dir: Path, name: str) -> list[Path]:
    """Save PNG (300 dpi) and PDF; return paths."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in ("png", "pdf"):
        p = out_dir / f"{name}.{ext}"
        # No creation date in PDFs, so regenerating a figure from the same results gives identical bytes
        meta = {"CreationDate": None} if ext == "pdf" else None
        fig.savefig(p, dpi=300, bbox_inches="tight", metadata=meta)
        paths.append(p)
    plt.close(fig)
    return paths
