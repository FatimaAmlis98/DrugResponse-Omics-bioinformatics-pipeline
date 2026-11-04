"""Pathway-level persistence with preranked GSEA (GSEApy) on effect-size rankings."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def load_gmt(path: Path) -> dict[str, list[str]]:
    """Read a GMT file into {set_name: [genes]}."""
    sets = {}
    for line in Path(path).read_text().splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            sets[parts[0]] = [g for g in parts[2:] if g]
    if not sets:
        raise ValueError(f"no gene sets parsed from {path}")
    return sets


def residualize_by_expression(stat: pd.Series, expression: pd.Series, n_bins: int = 20) -> pd.Series:
    """Remove expression-level trends from a gene ranking before GSEA.

    Genes are split into ``n_bins`` quantile bins of baseline expression and each bin's median is
    subtracted, so a gene set is compared with genes of similar expression. This guards against
    global shifts (e.g. broad transcriptional repression in a dormant state) that would otherwise
    make every highly expressed gene set look enriched in the same direction.
    """
    df = pd.DataFrame({"stat": stat, "expr": expression}).dropna()
    if len(df) < n_bins * 5:
        raise ValueError("too few genes to residualize by expression")
    bins = pd.qcut(df["expr"].rank(method="first"), n_bins, labels=False)
    return (df["stat"] - df.groupby(bins)["stat"].transform("median")).rename(stat.name)


def prerank(
    ranking: pd.Series,
    gene_sets: dict[str, list[str]],
    seed: int,
    permutations: int = 1000,
    min_size: int = 15,
    max_size: int = 500,
) -> pd.DataFrame:
    """Preranked GSEA. ``ranking`` is indexed by gene symbol (duplicates averaged, NaN dropped).

    Returns one row per gene set: nes, pval, fdr (GSEApy's FDR within this ranking), size, lead_genes.
    """
    import gseapy

    r = ranking.dropna()
    r = r.groupby(level=0).mean().sort_values(ascending=False)
    if r.empty:
        raise ValueError("empty ranking")
    res = gseapy.prerank(
        rnk=r,
        gene_sets=gene_sets,
        permutation_num=permutations,
        min_size=min_size,
        max_size=max_size,
        seed=seed,
        threads=1,
        outdir=None,
        verbose=False,
    ).res2d
    out = pd.DataFrame(
        {
            "pathway": res["Term"].astype(str),
            "nes": pd.to_numeric(res["NES"], errors="coerce"),
            "pval": pd.to_numeric(res["NOM p-val"], errors="coerce"),
            "fdr": pd.to_numeric(res["FDR q-val"], errors="coerce"),
            "size": res["Tag %"].astype(str),
            "lead_genes": res["Lead_genes"].astype(str),
        }
    )
    return out.set_index("pathway")


def classify_pathway_persistence(treat: pd.DataFrame, wd: pd.DataFrame, fdr: float = 0.05) -> pd.DataFrame:
    """Join treatment and post-withdrawal GSEA results and label each pathway.

    persistent: FDR < fdr in both, same NES sign; reversed: significant on treatment, not after;
    opposite: significant in both with opposite signs; post_withdrawal_only; none.
    """
    df = treat[["nes", "fdr"]].add_suffix("_treat").join(wd[["nes", "fdr"]].add_suffix("_wd"), how="outer")
    st = df.fdr_treat < fdr
    sw = df.fdr_wd < fdr
    same = np.sign(df.nes_treat) == np.sign(df.nes_wd)
    df["call"] = np.select(
        [st & sw & same, st & sw & ~same, st & ~sw, ~st & sw],
        ["persistent", "opposite", "reversed", "post_withdrawal_only"],
        default="none",
    )
    return df
