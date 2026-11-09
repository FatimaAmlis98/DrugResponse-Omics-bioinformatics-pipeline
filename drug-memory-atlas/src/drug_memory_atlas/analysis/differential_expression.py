"""Replicate-aware differential expression on raw counts (bulk or pseudobulk) with PyDESeq2."""

from __future__ import annotations

import gzip
import logging
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


def read_htseq_counts(path: Path) -> pd.Series:
    """Read one HTSeq-count file; drops '__' summary rows and Ensembl version suffixes."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        s = pd.read_csv(f, sep="\t", header=None, index_col=0).iloc[:, 0]
    s = s[~s.index.str.startswith("__")]
    s.index = s.index.str.replace(r"\.\d+$", "", regex=True)
    if s.index.duplicated().any():
        s = s.groupby(level=0).sum()
    if (s < 0).any() or not np.allclose(s, s.round()):
        raise ValueError(f"{path.name}: counts must be non-negative integers (is this normalized data?)")
    return s.astype(int)


def check_raw_counts(counts: pd.DataFrame) -> None:
    """Refuse non-count input: DESeq2 must not be given normalized or log values."""
    values = counts.to_numpy()
    if (values < 0).any() or not np.allclose(values, np.round(values)):
        raise ValueError("expected raw integer counts (found negative or non-integer values)")


def run_deseq(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    group_col: str,
    test: str,
    reference: str,
    min_replicates: int = 2,
    min_count: int = 10,
) -> pd.DataFrame:
    """DESeq2 Wald test of ``test`` vs ``reference`` using only samples from those two groups.

    ``counts``: samples x genes raw counts. ``metadata`` indexed by sample with ``group_col``.
    Genes with total count < ``min_count`` across the used samples are removed first.
    Returns baseMean, log2FoldChange (shrunk is not applied; raw MLE LFC), lfcSE, stat, pvalue,
    padj (BH within this contrast), plus n_test and n_ref.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    check_raw_counts(counts)
    meta = metadata.loc[metadata[group_col].isin([test, reference])].copy()
    n_test = int((meta[group_col] == test).sum())
    n_ref = int((meta[group_col] == reference).sum())
    if min(n_test, n_ref) < min_replicates:
        raise ValueError(f"{test} (n={n_test}) vs {reference} (n={n_ref}): need >= {min_replicates} replicates each")
    sub = counts.loc[meta.index]
    sub = sub.loc[:, sub.sum(axis=0) >= min_count]
    meta[group_col] = pd.Categorical(meta[group_col], categories=[reference, test])
    dds = DeseqDataSet(
        counts=sub,
        metadata=meta[[group_col]],
        design=f"~{group_col}",
        refit_cooks=True,
        inference=DefaultInference(n_cpus=1),
        quiet=True,
    )
    dds.deseq2()
    stats = DeseqStats(dds, contrast=[group_col, test, reference], inference=DefaultInference(n_cpus=1), quiet=True)
    stats.summary()
    res = stats.results_df.copy()
    res["n_test"], res["n_ref"] = n_test, n_ref
    res["contrast"] = f"{test}_vs_{reference}"
    return res
