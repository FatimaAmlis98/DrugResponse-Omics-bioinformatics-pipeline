"""Sensitivity analyses for the single-cell results.

1. Organoid MSS Exp 1 persistence (projection) across responsive-gene thresholds (|beta_treat| >= 0.25,
   0.5, 1.0) and per-cell depth (1,000 / 1,500 / 2,000 UMIs). Primary setting: 0.5 and 1,500.
2. Selection vs within-lineage decomposition after excluding the 1 or 3 most abundant clones of the
   post-treatment sample (from both conditions): melanoma GSE279162 arms and organoid MSS Exp 1 drugs.
   Tests how much the selection share depends on a few dominant clones.

Outputs: reports/statistical_results/sensitivity_singlecell/
"""

from __future__ import annotations

import json
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import run_gse279162_lineage as mel  # noqa: E402
import run_oliveira_persistence as org  # noqa: E402

from drug_memory_atlas.analysis.lineage import decompose_shift, vector_shares  # noqa: E402
from drug_memory_atlas.analysis.persistence import reversibility_summary  # noqa: E402
from drug_memory_atlas.config import PROCESSED_DIR, REPORTS_DIR  # noqa: E402
from drug_memory_atlas.preprocessing.normalization import (  # noqa: E402
    downsample_cells,
    log_normalize_fixed_depth,
)
from drug_memory_atlas.preprocessing.qc import flag_low_quality, qc_metrics  # noqa: E402
from drug_memory_atlas.provenance import ProvenanceRecord, append_record  # noqa: E402

OUT = REPORTS_DIR / "statistical_results" / "sensitivity_singlecell"
LEDGER = PROCESSED_DIR / "provenance.jsonl"
PARAMS = {
    "thresholds": [0.25, 0.5, 1.0],
    "depths": [1000, 1500, 2000],
    "drop_top": [0, 1, 3],
    "min_detect_frac": 0.05,
    "min_cells_per_clone": 3,
    "seed": 20261106,
}


def prepare(a, depth, rng):
    Y, keep = downsample_cells(sp.csr_matrix(a.X), depth, rng)
    obs = a.obs[keep].reset_index(drop=True)
    gmask = np.asarray((Y > 0).mean(0)).ravel() >= PARAMS["min_detect_frac"]
    expr = log_normalize_fixed_depth(Y[:, gmask], depth)
    return obs, expr, a.var_names[gmask]


def drop_top_shares(x, c0, c1, m0, m1, n_drop):
    """Decomposition shares after removing the n_drop most abundant clones of the later condition."""
    clones1 = pd.Series(c1[m1]).dropna()
    top = list(clones1.value_counts().index[:n_drop]) if n_drop else []
    k0 = m0 & ~pd.Series(c0).isin(top).to_numpy()
    k1 = m1 & ~pd.Series(c1).isin(top).to_numpy()
    d = decompose_shift(
        x.loc[k0].reset_index(drop=True),
        pd.Series(c0[k0], dtype=object),
        x.loc[k1].reset_index(drop=True),
        pd.Series(c1[k1], dtype=object),
        PARAMS["min_cells_per_clone"],
    )
    sh = vector_shares(d) if d.n_shared_clones.iloc[0] > 0 else {}
    return {"n_shared_clones": int(d.n_shared_clones.iloc[0]), **{f"share_{k}": v for k, v in sh.items()}}


def organoid(rng):
    a = org.load()
    qc_metrics(a)
    a = a[flag_low_quality(a.obs, "sample_id", 4.0, 20.0).qc_pass.to_numpy()].copy()
    pers, dec = [], []
    for depth in PARAMS["depths"]:
        obs, expr, genes = prepare(a, depth, rng)
        cond, series = org.build_series(obs)
        clones = obs.clone_id.to_numpy(dtype=object)
        for d, k_par, k_und, k_exp in series:
            m = {k: cond == k for k in (k_par, k_und, k_exp)}
            mean = {k: expr[v].mean(0) for k, v in m.items()}
            bt, bw = mean[k_und] - mean[k_par], mean[k_exp] - mean[k_par]
            for thr in PARAMS["thresholds"]:
                resp = np.flatnonzero(np.abs(bt) >= thr)
                if resp.size < 5:
                    continue
                s = reversibility_summary(bt[resp], bw[resp])
                pers.append(
                    {
                        "drug": d,
                        "depth": depth,
                        "threshold": thr,
                        "n_genes": int(resp.size),
                        "projection": s["projection"],
                        "primary": depth == 1500 and thr == 0.5,
                    }
                )
            if depth == 1500:
                X = pd.DataFrame(expr, columns=genes)
                for n in PARAMS["drop_top"]:
                    dec.append(
                        {
                            "dataset": "organoid_MSS_exp1",
                            "comparison": f"{d}: parental -> expansion",
                            "drop_top_clones": n,
                            **drop_top_shares(X, clones, clones, m[k_par], m[k_exp], n),
                        }
                    )
        print(f"organoid depth {depth} done", flush=True)
    return pd.DataFrame(pers), pd.DataFrame(dec)


def melanoma(rng):
    a = mel.load_all()
    qc_metrics(a)
    a = a[flag_low_quality(a.obs, "sample_id", 4.0, 10.0).qc_pass.to_numpy()].copy()
    obs, expr, genes = prepare(a, 1500, rng)
    X = pd.DataFrame(expr, columns=genes)
    clones = obs.clone_id.to_numpy(dtype=object)
    naive = (obs.condition == "Naive").to_numpy()
    rows = []
    for arm in mel.ARMS:
        m1 = (obs.condition == arm).to_numpy()
        for n in PARAMS["drop_top"]:
            rows.append(
                {
                    "dataset": "melanoma_GSE279162",
                    "comparison": f"{arm} vs untreated",
                    "drop_top_clones": n,
                    **drop_top_shares(X, clones, clones, naive, m1, n),
                }
            )
    return pd.DataFrame(rows)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(PARAMS["seed"])
    pers, dec_org = organoid(rng)
    pers.to_csv(OUT / "organoid_persistence_grid.csv", index=False)
    dec_mel = melanoma(rng)
    dec = pd.concat([dec_mel, dec_org], ignore_index=True)
    dec.to_csv(OUT / "decomposition_drop_dominant_clones.csv", index=False)
    (OUT / "run_parameters.json").write_text(json.dumps(PARAMS, indent=2))
    for p in OUT.glob("*.*"):
        append_record(
            ProvenanceRecord.for_file(
                p,
                inputs=["data/interim/oliveira2025", "data/raw/GSE279162"],
                step="singlecell_sensitivity",
                parameters=PARAMS,
            ),
            LEDGER,
        )
    with pd.option_context("display.width", 200):
        print(pers.pivot_table(index="drug", columns=["depth", "threshold"], values="projection").round(2))
        print(dec.pivot_table(index="comparison", columns="drop_top_clones", values="share_selection").round(2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
