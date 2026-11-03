"""Expression loaders. 10x matrices with expressed lineage barcodes stored as 'Custom' features."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp


def load_10x_with_lineage(prefix: Path, sample_id: str):
    """Load a 10x '<prefix>matrix.mtx.gz' trio; split gene and lineage-barcode features.

    Returns (adata_genes, lineage_counts) where lineage_counts is a cells x barcodes sparse
    matrix (CSR) with barcode names in ``.uns['lineage_features']`` of the AnnData.
    Raises if the matrix is not raw integer counts.
    """
    import anndata as ad
    import scipy.io

    mtx = scipy.io.mmread(f"{prefix}matrix.mtx.gz").tocsr().T.tocsr()  # cells x features
    feats = pd.read_csv(f"{prefix}features.tsv.gz", sep="\t", header=None, names=["id", "name", "type"])
    cells = pd.read_csv(f"{prefix}barcodes.tsv.gz", sep="\t", header=None)[0].astype(str)
    if mtx.shape != (len(cells), len(feats)):
        raise ValueError(f"{sample_id}: matrix shape {mtx.shape} does not match barcodes/features")
    if mtx.nnz and not np.all(mtx.data == np.round(mtx.data)):
        raise ValueError(f"{sample_id}: non-integer values; expected raw UMI counts")
    is_gene = (feats["type"] == "Gene Expression").to_numpy()
    genes = feats.loc[is_gene]
    a = ad.AnnData(
        X=mtx[:, is_gene].astype(np.float32),
        obs=pd.DataFrame(index=sample_id + "_" + cells.to_numpy()),
        var=pd.DataFrame({"gene_id": genes["id"].to_numpy()}, index=genes["name"].to_numpy()),
    )
    a.var_names_make_unique()
    a.obs["sample_id"] = sample_id
    a.obs["cell_barcode"] = cells.to_numpy()
    lineage = mtx[:, ~is_gene].tocsr()
    a.uns["lineage_features"] = feats.loc[~is_gene, "id"].tolist()
    return a, lineage


def assign_clones(lineage: sp.csr_matrix, names: list[str], min_umi: int = 2, min_ratio: float = 2.0) -> pd.DataFrame:
    """Assign each cell to its dominant lineage barcode.

    A cell is 'assigned' when its top barcode has >= ``min_umi`` UMIs and at least ``min_ratio``
    times the UMIs of the second barcode; 'ambiguous' when the second is too close (possible
    doublet or multiple integrations); 'none' when no barcode reaches ``min_umi``.
    """
    lineage = lineage.tocsr()
    n = lineage.shape[0]
    top_id = np.full(n, -1)
    top = np.zeros(n)
    second = np.zeros(n)
    n_bc = np.diff(lineage.indptr)
    for i in range(n):
        lo, hi = lineage.indptr[i], lineage.indptr[i + 1]
        if hi == lo:
            continue
        vals = lineage.data[lo:hi]
        order = np.argsort(vals)[::-1]
        top_id[i] = lineage.indices[lo + order[0]]
        top[i] = vals[order[0]]
        second[i] = vals[order[1]] if len(vals) > 1 else 0
    status = np.where(top < min_umi, "none", np.where(top >= min_ratio * second, "assigned", "ambiguous"))
    clone = np.where(status == "assigned", np.array(names + [""], dtype=object)[top_id], None)
    return pd.DataFrame(
        {
            "clone_id": clone,
            "clone_status": status,
            "clone_top_umi": top,
            "clone_second_umi": second,
            "clone_n_barcodes": n_bc,
        }
    )
