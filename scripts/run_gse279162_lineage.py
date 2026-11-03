"""GSE279162 (WM989 melanoma, barcoded scRNA-seq): QC, clone assignment, and the decomposition of
post-treatment expression shifts into clonal selection vs within-lineage change.

Comparisons (reference = untreated naive population, 3 sequencing lanes of one population):
  post-withdrawal arms: Cisplatin, Doxorubicin (2 weeks drug + 2 weeks holiday)
  continuous arms (on drug at harvest, for contrast): Dabrafenib, Trametinib, CoCl2, Acid
  negative control: Naive lane 1+2 vs Naive lane 3 (same population; expected shift ~ 0)

Depth: untreated lanes were sequenced ~4-10x deeper than some arms. Every cell is downsampled to
DEPTH UMIs (cells below DEPTH are excluded and counted) before log-normalisation, so that depth
cannot masquerade as within-lineage change.

Uncertainty: n = 1 sample per arm, so there is no biological-replicate uncertainty. The CIs below
resample clones (the lineage units) with replacement and describe sampling variability across
clones only. Evidence from this dataset is exploratory (E2 at most).

Outputs: reports/statistical_results/GSE279162/
"""

from __future__ import annotations

import json
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

from drug_memory_atlas.analysis.lineage import clone_frequencies, decompose_shift, diversity, vector_shares
from drug_memory_atlas.config import PROCESSED_DIR, RAW_DIR, REPORTS_DIR
from drug_memory_atlas.data.loaders import assign_clones, load_10x_with_lineage
from drug_memory_atlas.preprocessing.qc import flag_low_quality, qc_metrics, qc_summary
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

ACC = "GSE279162"
OUT = REPORTS_DIR / "statistical_results" / ACC
LEDGER = PROCESSED_DIR / "provenance.jsonl"
PARAMS = {
    "qc_nmads": 4.0,
    "max_mito_floor": 10.0,
    "clone_min_umi": 2,
    "clone_min_ratio": 2.0,
    "depth": 1500,
    "min_detect_frac": 0.05,
    "min_cells_per_clone": 3,
    "n_boot": 300,
    "seed": 20261103,
}
ARMS = {
    "Cisplatin": "post_withdrawal",
    "Doxorubicin": "post_withdrawal",
    "Dabrafenib": "continuous",
    "Trametinib": "continuous",
    "CoCl2": "continuous",
    "Acid": "continuous",
}


def load_all():
    import anndata as ad

    meta = pd.read_csv(PROCESSED_DIR / ACC / "sample_metadata.csv")
    adatas, clone_tables = [], []
    for _, row in meta.iterrows():
        gsm = row["sample_id"]
        prefix = next((RAW_DIR / ACC).glob(f"{gsm}_*_matrix.mtx.gz")).as_posix().replace("matrix.mtx.gz", "")
        label = prefix.split(f"{gsm}_")[1].replace("_filtered_", "")
        a, lin = load_10x_with_lineage(prefix, label)
        cl = assign_clones(lin, a.uns.pop("lineage_features"), PARAMS["clone_min_umi"], PARAMS["clone_min_ratio"])
        cl.index = a.obs_names
        a.obs = a.obs.join(cl)
        a.obs["condition"] = row["condition"]
        a.obs["gsm"] = gsm
        adatas.append(a)
        clone_tables.append(cl.assign(sample=label))
    return ad.concat(adatas, join="inner", merge="same")


def downsample(X: sp.csr_matrix, depth: int, rng: np.random.Generator) -> tuple[sp.csr_matrix, np.ndarray]:
    """Multinomial-free exact downsampling of each cell to `depth` UMIs (cells below are dropped)."""
    X = X.tocsr().astype(np.int64)
    totals = np.asarray(X.sum(1)).ravel()
    keep = totals >= depth
    rows, cols, vals = [], [], []
    for out_i, i in enumerate(np.flatnonzero(keep)):
        lo, hi = X.indptr[i], X.indptr[i + 1]
        idx, cnt = X.indices[lo:hi], X.data[lo:hi]
        picked = rng.choice(np.repeat(np.arange(len(idx)), cnt), size=depth, replace=False)
        u, c = np.unique(picked, return_counts=True)
        rows.append(np.full(len(u), out_i))
        cols.append(idx[u])
        vals.append(c)
    Y = sp.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(int(keep.sum()), X.shape[1])
    )
    return Y, keep


def clone_bootstrap(x0, c0, x1, c1, n_boot, rng, min_cells):
    """Resample shared clones with replacement; return CI of vector shares."""
    n0 = c0.value_counts()
    n1 = c1.value_counts()
    shared = np.array(sorted(set(n0.index[n0 >= min_cells]) & set(n1.index[n1 >= min_cells])))
    draws = []
    idx0 = {k: np.flatnonzero(c0.to_numpy() == k) for k in shared}
    idx1 = {k: np.flatnonzero(c1.to_numpy() == k) for k in shared}
    for _ in range(n_boot):
        pick = rng.choice(shared, size=len(shared), replace=True)
        # relabel duplicates so each draw is its own clone
        i0 = np.concatenate([idx0[k] for k in pick])
        i1 = np.concatenate([idx1[k] for k in pick])
        lab0 = np.concatenate([[f"{k}#{j}"] * len(idx0[k]) for j, k in enumerate(pick)])
        lab1 = np.concatenate([[f"{k}#{j}"] * len(idx1[k]) for j, k in enumerate(pick)])
        d = decompose_shift(
            x0.iloc[i0].reset_index(drop=True),
            pd.Series(lab0, dtype=object),
            x1.iloc[i1].reset_index(drop=True),
            pd.Series(lab1, dtype=object),
            min_cells,
        )
        draws.append(vector_shares(d))
    df = pd.DataFrame(draws)
    return df.quantile([0.025, 0.975])


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(PARAMS["seed"])
    adata = load_all()
    qc_metrics(adata)
    flags = flag_low_quality(adata.obs, "sample_id", PARAMS["qc_nmads"], PARAMS["max_mito_floor"])
    summ = qc_summary(adata.obs, flags, "sample_id")
    clone_rate = adata.obs.groupby("sample_id", observed=True).clone_status.value_counts(normalize=True).unstack()
    summ = summ.join(clone_rate.add_prefix("clone_"))
    adata = adata[flags.qc_pass.to_numpy()].copy()

    Y, keep = downsample(adata.X, PARAMS["depth"], rng)
    below = pd.Series(~keep, index=adata.obs_names).groupby(adata.obs.sample_id, observed=True).sum()
    summ["removed_below_depth"] = below
    adata = adata[keep].copy()
    adata.X = Y.astype(np.float32)
    summ["cells_analysed"] = adata.obs.groupby("sample_id", observed=True).size()
    summ.to_csv(OUT / "qc_summary.csv")
    flags.attrs["thresholds"].to_csv(OUT / "qc_thresholds.csv", index=False)

    detect = np.asarray((adata.X > 0).mean(0)).ravel()
    genes = adata.var_names[detect >= PARAMS["min_detect_frac"]]
    lognorm = np.log1p(adata[:, genes].X.toarray() / PARAMS["depth"] * 1e4)
    expr = pd.DataFrame(lognorm, index=adata.obs_names, columns=genes)
    obs = adata.obs

    # clonal composition
    div_rows = []
    for s, o in obs.groupby("sample_id", observed=True):
        div_rows.append({"sample_id": s, **diversity(clone_frequencies(o.clone_id))})
    pd.DataFrame(div_rows).to_csv(OUT / "clone_diversity.csv", index=False)

    naive = obs.condition == "Naive"
    comparisons = [(arm, naive, obs.condition == arm, kind) for arm, kind in ARMS.items()]
    lane = obs.sample_id.astype(str)
    comparisons.append(("NEGATIVE_CONTROL_naive_lanes", lane.isin(["Naive1", "Naive2"]), lane == "Naive3", "control"))

    rows, gene_tables = [], []
    for name, m0, m1, kind in comparisons:
        x0, x1 = expr.loc[m0.to_numpy()], expr.loc[m1.to_numpy()]
        c0, c1 = obs.clone_id[m0.to_numpy()], obs.clone_id[m1.to_numpy()]
        d = decompose_shift(x0, c0, x1, c1, PARAMS["min_cells_per_clone"])
        shares = vector_shares(d) if d.n_shared_clones.iloc[0] > 0 else {}
        ci = (
            clone_bootstrap(
                x0, c0.fillna(""), x1, c1.fillna(""), PARAMS["n_boot"], rng, PARAMS["min_cells_per_clone"]
            )
            if shares
            else None
        )
        row = {
            "comparison": name,
            "kind": kind,
            "n_cells_ref": int(len(x0)),
            "n_cells_test": int(len(x1)),
            "assigned_frac_test": float(c1.notna().mean()),
            "n_shared_clones": int(d.n_shared_clones.iloc[0]),
            "shared_cell_frac_ref": float(d.get("shared_cell_fraction_0", pd.Series([np.nan])).iloc[0]),
            "shared_cell_frac_test": float(d.get("shared_cell_fraction_1", pd.Series([np.nan])).iloc[0]),
            "shift_norm": float(np.linalg.norm(d.total)),
        }
        for k, v in shares.items():
            row[f"share_{k}"] = v
            if ci is not None:
                row[f"share_{k}_ci_low"] = float(ci.loc[0.025, k])
                row[f"share_{k}_ci_high"] = float(ci.loc[0.975, k])
        rows.append(row)
        gene_tables.append(d.assign(comparison=name))
        print(f"{name}: {json.dumps({k: round(v, 3) if isinstance(v, float) else v for k, v in row.items()})}")

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "decomposition_summary.csv", index=False)
    pd.concat(gene_tables).to_csv(OUT / "decomposition_genes.csv.gz", index_label="gene")
    (OUT / "run_parameters.json").write_text(json.dumps({"parameters": PARAMS, "n_genes": len(genes)}, indent=2))
    for p in OUT.iterdir():
        if p.suffix in {".csv", ".gz", ".json"}:
            append_record(
                ProvenanceRecord.for_file(
                    p,
                    inputs=[str(RAW_DIR / ACC)],
                    step="gse279162_lineage",
                    parameters=PARAMS,
                    source_ids=[ACC],
                ),
                LEDGER,
            )
    print(summ.to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
