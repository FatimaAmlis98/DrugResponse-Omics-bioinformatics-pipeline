"""Figure style and saving. Every figure is saved as PNG (300 dpi) and PDF with a
provenance footer naming the source files and the generating function."""

from __future__ import annotations

from datetime import UTC, datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import __version__  # noqa: E402

# Okabe–Ito colour-blind-safe palette
PALETTE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442",
           "#000000"]


def set_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10,
        "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100,
        "savefig.bbox": "tight", "axes.prop_cycle": matplotlib.cycler(color=PALETTE),
    })


def save_figure(fig: plt.Figure, out_dir: Path, name: str, provenance: str) -> list[Path]:
    """Add a provenance footer and save ``name``.png and ``name``.pdf."""
    stamp = datetime.now(UTC).strftime("%Y-%m-%d")
    fig.text(0.0, -0.02, f"Source: {provenance} | drugresponse-omics {__version__} | {stamp}",
             fontsize=6, color="#555555", ha="left", va="top", transform=fig.transFigure)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / f"{name}.png", out_dir / f"{name}.pdf"]
    fig.savefig(paths[0], dpi=300)
    fig.savefig(paths[1])
    plt.close(fig)
    return paths
