"""Expression extraction from the Cell Model Passports RNA-seq release.

The release (``rnaseq_all_<date>.zip``) is one long-format CSV with one row per
(model, gene, sequencing source). This module streams it and keeps only the requested
models, so the 5.6 GB file never has to be held in memory.
"""

from __future__ import annotations

import logging
import zipfile
from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

CMP_COLUMNS = ["model_id", "gene_symbol", "ensembl_gene_id", "rsem_tpm", "data_source"]


def stream_cmp_rnaseq(zip_path: Path, model_ids: Iterable[str],
                      chunksize: int = 2_000_000) -> pd.DataFrame:
    """Return long-format rows of the CMP RNA-seq release for ``model_ids`` only."""
    wanted = set(model_ids)
    with zipfile.ZipFile(zip_path) as zf:
        members = [n for n in zf.namelist() if n.endswith(".csv")]
        if len(members) != 1:
            raise ValueError(f"Expected one CSV in {zip_path}, found {members}")
        parts = []
        with zf.open(members[0]) as fh:
            for chunk in pd.read_csv(fh, usecols=CMP_COLUMNS, chunksize=chunksize,
                                     dtype={"model_id": str, "gene_symbol": str,
                                            "ensembl_gene_id": str, "data_source": str}):
                keep = chunk[chunk["model_id"].isin(wanted)]
                if len(keep):
                    parts.append(keep)
    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=CMP_COLUMNS)
    logger.info("Kept %d rows for %d of %d requested models", len(out),
                out["model_id"].nunique(), len(wanted))
    return out


def source_inventory(long: pd.DataFrame) -> pd.DataFrame:
    """Per model: which sequencing sources have non-missing TPM, and how many genes."""
    ok = long[long["rsem_tpm"].notna()]
    inv = ok.groupby(["model_id", "data_source"])["gene_symbol"].nunique().unstack(fill_value=0)
    inv.columns = [f"n_genes_{c}" for c in inv.columns]
    inv["sources"] = inv.gt(0).apply(lambda r: ";".join(c.replace("n_genes_", "")
                                                        for c, v in r.items() if v), axis=1)
    return inv.reset_index()


def detect_tpm_scale(values_by_model: pd.DataFrame, tol: float = 0.05) -> str:
    """Return 'log2p1' or 'linear' by checking which interpretation sums to ~1e6 per model.

    TPM values sum to one million per sample. Despite its name, the CMP ``rsem_tpm``
    column in ``rnaseq_all_20250117`` holds log2(TPM+1) (verified 2026-11-03: per-model
    sums of 2^x - 1 are ~1e6). Raises if neither interpretation fits, rather than guessing.
    """
    lin = values_by_model.sum(axis=1, skipna=True).median()
    unlog = (np.power(2.0, values_by_model) - 1).sum(axis=1, skipna=True).median()
    if abs(unlog / 1e6 - 1) < tol:
        return "log2p1"
    if abs(lin / 1e6 - 1) < tol:
        return "linear"
    raise ValueError(f"Cannot determine TPM scale: median sums linear={lin:.0f}, "
                     f"2^x-1={unlog:.0f}; neither is ~1e6")


def to_matrix(long: pd.DataFrame, source_priority: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    """Pivot to a (models x Ensembl genes) log2(TPM+1) matrix, one source per model.

    For each model, the first source in ``source_priority`` with TPM values is used.
    The input scale is detected per source (see :func:`detect_tpm_scale`) and the result
    is always log2(TPM+1). Returns the matrix and the chosen source per model.
    """
    ok = long[long["rsem_tpm"].notna()]
    available = ok.groupby("model_id")["data_source"].agg(set)
    chosen = available.map(lambda s: next((p for p in source_priority if p in s), None))
    if chosen.isna().any():
        missing = sorted(chosen[chosen.isna()].index)
        raise ValueError(f"No prioritised source for models {missing}")
    sel = ok.merge(chosen.rename("chosen").reset_index(), on="model_id")
    sel = sel[sel["data_source"] == sel["chosen"]]
    if sel.duplicated(["model_id", "ensembl_gene_id"]).any():
        sel = sel.groupby(["model_id", "ensembl_gene_id"], as_index=False)["rsem_tpm"].mean()
    mat = sel.pivot(index="model_id", columns="ensembl_gene_id", values="rsem_tpm").astype(float)
    out = mat.copy()
    for src in chosen.unique():
        rows = chosen.index[chosen == src]
        scale = detect_tpm_scale(mat.loc[rows])
        logger.info("Expression source %s: input scale detected as %s", src, scale)
        if scale == "linear":
            out.loc[rows] = np.log2(mat.loc[rows] + 1.0)
    return out, chosen
