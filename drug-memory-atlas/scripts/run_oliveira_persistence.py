"""Oliveira et al. 2025 colorectal organoids (MSS F-016, batch 1): persistence after a drug holiday and
the selection vs within-lineage decomposition, per first-line drug.

Stages (authors' metadata): parental (DMSO) -> under_drug (first window) -> expansion (after a
2-week drug holiday). For each first-line drug d:
  beta_treat = mean(under_drug_d) - mean(parental)      (log-normalised, depth-equalised)
  beta_wd    = mean(expansion_d) - mean(parental)
  projection = (beta_wd . beta_treat) / ||beta_treat||^2 over treatment-responsive genes
Uncertainty: one sample per stage (the 3 wells were pooled), so no biological replicates. Intervals
come from a cluster bootstrap that resamples clones (unassigned cells as singletons) within each
condition, which respects clonal correlation but is NOT biological replication. Evidence: E2 at most.

Negative control: parental cells split at random into two halves (projection expected ~ 0 against
each drug's signature).

Outputs: reports/statistical_results/Oliveira2025/
"""

from __future__ import annotations

import json
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from drug_memory_atlas.analysis.lineage import clone_frequencies, decompose_shift, diversity, vector_shares
from drug_memory_atlas.analysis.persistence import reversibility_summary
from drug_memory_atlas.config import DATA_DIR, PROCESSED_DIR, REPORTS_DIR
from drug_memory_atlas.preprocessing.normalization import downsample_cells, log_normalize_fixed_depth
from drug_memory_atlas.preprocessing.qc import flag_low_quality, qc_metrics, qc_summary
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

BATCH = sys.argv[1] if len(sys.argv) > 1 else "MSS_batch1"
SRC = DATA_DIR / "interim" / "oliveira2025" / BATCH
OUT = REPORTS_DIR / "statistical_results" / "Oliveira2025" / ("" if BATCH == "MSS_batch1" else BATCH)
LEDGER = PROCESSED_DIR / "provenance.jsonl"
PARAMS = {
    "qc_nmads": 4.0,
    "max_mito_floor": 20.0,
    "depth": 1500,
    "min_detect_frac": 0.05,
    "min_abs_effect": 0.5,
    "min_cells_per_clone": 3,
    "n_boot": 300,
    "seed": 20261103,
}


def load():
    import anndata as ad

    X = scipy.io.mmread(SRC / "counts.mtx.gz").tocsr().T.tocsr()
    genes = pd.read_csv(SRC / "genes.tsv.gz", header=None)[0].astype(str).to_numpy()
    cells = pd.read_csv(SRC / "cells.tsv.gz", header=None)[0].astype(str).to_numpy()
    md = pd.read_csv(SRC / "cell_metadata.csv.gz", low_memory=False).set_index("cell").loc[cells]
    a = ad.AnnData(X=X.astype(np.float32), obs=md, var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    a.obs["clone_id"] = a.obs["bc44"].where(a.obs["bc44"].notna(), None)
    if "sample_id" not in a.obs:
        a.obs["sample_id"] = a.obs["orig.ident"].astype(str)
    return a


def build_series(obs: pd.DataFrame) -> tuple[np.ndarray, list[tuple[str, str, str, str]]]:
    """Condition label per cell and (name, parental, under_drug, expansion) series for this batch.

    MSS_batch1 (Experiment 1): one shared parental; first-window drugs from drug1/stage/treatment_window.
    MSI / MSS_batch2 (Experiment 2): each genotype background (none, CENPE, CENPE_MPS1 CIN induction)
    has its own DMSO parental; drug in drug2; stages DMSO -> under_drug -> expansion (3 weeks drug-free).
    """
    if "treatment_window" in obs:
        cond = np.where(obs.stage == "parental", "parental", None).astype(object)
        first = (obs.treatment_window == "1st").to_numpy()
        cond[first] = (obs.drug1[first] + "|" + obs.stage[first]).to_numpy()
        drugs = sorted(obs.drug1[first].dropna().unique())
        return cond, [(d, "parental", f"{d}|under_drug", f"{d}|expansion") for d in drugs]
    geno = obs.drug1.fillna("none").astype(str)
    stage = obs.stage.astype(str)
    is_parental = (stage == "DMSO") | (obs.drug2.astype(str) == "DMSO")  # MSS batch 2 labels DMSO by drug2
    cond = np.where(is_parental, geno + ":parental", geno + ":" + obs.drug2.astype(str) + "|" + stage)
    present = set(cond)
    series = []
    for g in sorted(geno.unique()):
        for d in sorted(obs.drug2[obs.drug2 != "DMSO"].dropna().unique()):
            keys = (f"{g}:parental", f"{g}:{d}|under_drug", f"{g}:{d}|expansion")
            if all(k in present for k in keys):
                series.append((f"{d} [{g}]", *keys))
    return cond.astype(object), series


def cluster_bootstrap_projection(expr, groups, clones, keys, genes, n_boot, rng):
    """Resample clones (clusters) with replacement within each condition; return projection draws."""
    clusters = {}
    for k in keys:
        cells = np.flatnonzero(groups == k)
        lab = clones[cells].copy()
        lab = np.where(pd.isna(lab), np.char.add("cell_", cells.astype(str)), lab.astype(str))
        clusters[k] = [cells[lab == u] for u in np.unique(lab)]
    X = expr[:, genes]
    draws = []
    for _ in range(n_boot):
        means = {}
        for k in keys:
            cl = clusters[k]
            pick = rng.integers(0, len(cl), len(cl))
            idx = np.concatenate([cl[i] for i in pick])
            means[k] = X[idx].mean(0)
        bt = means[keys[1]] - means[keys[0]]
        bw = means[keys[2]] - means[keys[0]]
        draws.append(bw @ bt / (bt @ bt))
    return np.array(draws)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(PARAMS["seed"])
    a = load()
    qc_metrics(a)
    flags = flag_low_quality(a.obs, "sample_id", PARAMS["qc_nmads"], PARAMS["max_mito_floor"])
    summ = qc_summary(a.obs, flags, "sample_id")
    a = a[flags.qc_pass.to_numpy()].copy()
    Y, keep = downsample_cells(sp.csr_matrix(a.X), PARAMS["depth"], rng)
    summ["removed_below_depth"] = pd.Series(~keep, index=a.obs_names).groupby(a.obs.sample_id).sum()
    a = a[keep].copy()
    summ["cells_analysed"] = a.obs.groupby("sample_id").size()
    summ["clone_assigned_frac"] = a.obs.groupby("sample_id").clone_id.apply(lambda s: s.notna().mean())
    summ.to_csv(OUT / "qc_summary.csv")

    detect = np.asarray((Y > 0).mean(0)).ravel()
    gmask = detect >= PARAMS["min_detect_frac"]
    genes = a.var_names[gmask]
    expr = log_normalize_fixed_depth(Y[:, gmask], PARAMS["depth"])
    obs = a.obs.reset_index(drop=True)
    clones = obs.clone_id.to_numpy(dtype=object)

    cond, series = build_series(obs)

    div = [{"sample_id": s, **diversity(clone_frequencies(o.clone_id))} for s, o in obs.groupby("sample_id")]
    pd.DataFrame(div).to_csv(OUT / "clone_diversity.csv", index=False)

    rows, dec_rows, gene_tables, full_tables = [], [], [], []
    for d, k_par, k_und, k_exp in series:
        m = {k: cond == k for k in (k_par, k_und, k_exp)}
        par = np.flatnonzero(m[k_par])
        half = rng.permutation(par)[: len(par) // 2]
        if min(v.sum() for v in m.values()) < 50:
            print(f"skip {d}: too few cells {[int(v.sum()) for v in m.values()]}")
            continue
        mean = {k: expr[v].mean(0) for k, v in m.items()}
        bt = mean[k_und] - mean[k_par]
        bw = mean[k_exp] - mean[k_par]
        resp = np.flatnonzero(np.abs(bt) >= PARAMS["min_abs_effect"])
        s = reversibility_summary(bt[resp], bw[resp])
        draws = cluster_bootstrap_projection(expr, cond, clones, [k_par, k_und, k_exp], resp, PARAMS["n_boot"], rng)
        # negative control: random half of parental vs the other half, projected on this drug's signature
        other = np.setdiff1d(par, half)
        null_proj = float(
            (expr[half][:, resp].mean(0) - expr[other][:, resp].mean(0)) @ bt[resp] / (bt[resp] @ bt[resp])
        )
        rows.append(
            {
                "drug": d,
                "n_parental": int(m[k_par].sum()),
                "n_under_drug": int(m[k_und].sum()),
                "n_expansion": int(m[k_exp].sum()),
                "n_responsive_genes": int(resp.size),
                "projection": s["projection"],
                "projection_ci_low": float(np.quantile(draws, 0.025)),
                "projection_ci_high": float(np.quantile(draws, 0.975)),
                "cosine": s["cosine"],
                "residual_fraction": s["residual_fraction"],
                "negative_control_projection": null_proj,
            }
        )
        gene_tables.append(pd.DataFrame({"gene": genes[resp], "beta_treat": bt[resp], "beta_wd": bw[resp], "drug": d}))
        full_tables.append(
            pd.DataFrame({"gene": genes, "beta_treat": bt, "beta_wd": bw, "mean_ref": mean[k_par], "drug": d})
        )
        # selection vs within-lineage for parental -> under_drug and parental -> expansion
        X = pd.DataFrame(expr, columns=genes)
        for k_to in (k_und, k_exp):
            dec = decompose_shift(
                X.loc[m[k_par]],
                pd.Series(clones[m[k_par]], dtype=object),
                X.loc[m[k_to]],
                pd.Series(clones[m[k_to]], dtype=object),
                PARAMS["min_cells_per_clone"],
            )
            sh = vector_shares(dec) if dec.n_shared_clones.iloc[0] > 0 else {}
            dec_rows.append(
                {
                    "drug": d,
                    "comparison": f"parental -> {k_to.split('|')[1]}",
                    "n_shared_clones": int(dec.n_shared_clones.iloc[0]),
                    "shared_cell_frac_ref": float(dec.get("shared_cell_fraction_0", pd.Series([np.nan])).iloc[0]),
                    "shared_cell_frac_test": float(dec.get("shared_cell_fraction_1", pd.Series([np.nan])).iloc[0]),
                    **{f"share_{k}": v for k, v in sh.items()},
                }
            )
        print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in rows[-1].items()}))

    pd.DataFrame(rows).to_csv(OUT / "persistence_by_drug.csv", index=False)
    pd.DataFrame(dec_rows).to_csv(OUT / "decomposition_summary.csv", index=False)
    pd.concat(gene_tables).to_csv(OUT / "persistence_genes.csv.gz", index=False)
    pd.concat(full_tables).to_csv(OUT / "full_effects.csv.gz", index=False)
    (OUT / "run_parameters.json").write_text(json.dumps({"batch": BATCH, "parameters": PARAMS}, indent=2))
    for p in OUT.iterdir():
        if p.suffix in {".csv", ".gz", ".json"}:
            append_record(
                ProvenanceRecord.for_file(
                    p, inputs=[str(SRC)], step="oliveira_persistence", parameters=PARAMS, source_ids=["zenodo:11058999"]
                ),
                LEDGER,
            )
    with pd.option_context("display.width", 220):
        print(pd.DataFrame(dec_rows).round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
