"""GSE253739 (WM989 melanoma, barcoded scRNA-seq): clonal dynamics under sequential treatment.

Design (GEO + PMC11003565 methods): one barcoded population split into three first treatments
(4 weeks): dabrafenib+trametinib (DabTram, continuous), CoCl2 (continuous), cisplatin (3 days drug,
then ~25 days drug-free). Each round-1 population was split again into the same three treatments
for a second round (9 round-2 samples). There is NO untreated scRNA-seq sample.

Analyses:
  1. Clone diversity per sample.
  2. Round 1 -> round 2 decomposition (selection vs within-lineage) for every first/second pair.
  3. Clone-level fate concordance: for clones present after round 1, log2 enrichment in each
     round-2 sample. Spearman correlation of enrichment between second drugs (same first drug)
     asks whether clones respond alike to different second treatments. The cisplatin -> cisplatin
     arm is a same-drug second exposure after a drug-free period: its enrichment is the only
     measured clone-level 'rechallenge' outcome in the project (composition only, no viability assay).

Evidence: n = 1 sample per condition; exploratory. Not independent of GSE279162 (same lab, cell line).
Outputs: reports/statistical_results/GSE253739/
"""

from __future__ import annotations

import itertools
import json
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

from drug_memory_atlas.analysis.lineage import (
    clone_bootstrap_shares,
    clone_frequencies,
    decompose_shift,
    diversity,
    split_baseline_concordance,
    vector_shares,
)
from drug_memory_atlas.config import PROCESSED_DIR, RAW_DIR, REPORTS_DIR
from drug_memory_atlas.data.loaders import assign_clones, load_10x_with_lineage
from drug_memory_atlas.preprocessing.normalization import downsample_cells, log_normalize_fixed_depth
from drug_memory_atlas.preprocessing.qc import flag_low_quality, qc_metrics, qc_summary
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

ACC = "GSE253739"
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
    "fate_min_cells_round1": 5,
    "pseudocount": 0.5,
    "n_boot": 100,
    "concordance_splits": 200,
    "seed": 20261104,
}
DRUGS = ["Cisplatin", "CoCl2", "DabTram"]


def load_all():
    import anndata as ad

    adatas = []
    for prefix_path in sorted((RAW_DIR / ACC).glob("GSM*_matrix.mtx.gz")):
        prefix = prefix_path.as_posix().replace("matrix.mtx.gz", "")
        gsm, label = prefix_path.name.split("_")[0], prefix_path.name.split("_")[1]
        first, _, second = label.partition("to")
        a, lin = load_10x_with_lineage(prefix, label)
        cl = assign_clones(lin, a.uns.pop("lineage_features"), PARAMS["clone_min_umi"], PARAMS["clone_min_ratio"])
        cl.index = a.obs_names
        a.obs = a.obs.join(cl)
        a.obs["gsm"] = gsm
        a.obs["first"] = first
        a.obs["second"] = second or "none"
        a.obs["round"] = 2 if second else 1
        adatas.append(a)
    return ad.concat(adatas, join="inner", merge="same")


def fate_table(obs: pd.DataFrame) -> pd.DataFrame:
    """Per first drug: clones with >= fate_min_cells_round1 cells after round 1 and their log2
    enrichment (round-2 frequency / round-1 frequency) in each round-2 sample."""
    rows = []
    pc = PARAMS["pseudocount"]
    for first in DRUGS:
        r1 = obs[(obs["round"] == 1) & (obs["first"] == first)].clone_id.dropna()
        n1 = r1.value_counts()
        keep = n1.index[n1 >= PARAMS["fate_min_cells_round1"]]
        f1 = (n1 + pc) / (n1.sum() + pc * len(n1))
        for second in DRUGS:
            r2 = obs[(obs["round"] == 2) & (obs["first"] == first) & (obs["second"] == second)].clone_id.dropna()
            n2 = r2.value_counts().reindex(n1.index, fill_value=0)
            f2 = (n2 + pc) / (r2.size + pc * len(n1))
            for k in keep:
                rows.append(
                    {
                        "first": first,
                        "second": second,
                        "clone": k,
                        "cells_round1": int(n1[k]),
                        "cells_round2": int(n2[k]),
                        "log2_enrichment": float(np.log2(f2[k] / f1[k])),
                    }
                )
    return pd.DataFrame(rows)


def fate_concordance(fates: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Do clones fare alike under two different second treatments (same first treatment)?

    Uses split_baseline_concordance: the round-1 baseline is split at random into independent halves
    so that its sampling noise cannot induce a positive correlation (the naive value is kept for
    comparison). Writes clone_fate_concordance.csv.
    """
    rows = []
    for first in DRUGS:
        f = fates[fates["first"] == first]
        n1 = f.drop_duplicates("clone").set_index("clone").cells_round1
        n2 = f.pivot(index="clone", columns="second", values="cells_round2").loc[n1.index]
        for s1, s2 in itertools.combinations(DRUGS, 2):
            res = split_baseline_concordance(
                n1.to_numpy(),
                n2[s1].to_numpy(),
                n2[s2].to_numpy(),
                rng,
                PARAMS["concordance_splits"],
                PARAMS["pseudocount"],
            )
            rows.append({"first": first, "second_a": s1, "second_b": s2, **res})
    conc = pd.DataFrame(rows)
    conc.to_csv(OUT / "clone_fate_concordance.csv", index=False)
    return conc


def main() -> int:
    if "--concordance-only" in sys.argv:
        conc = fate_concordance(pd.read_csv(OUT / "clone_fates.csv.gz"), np.random.default_rng(PARAMS["seed"]))
        append_record(
            ProvenanceRecord.for_file(
                OUT / "clone_fate_concordance.csv",
                inputs=[str(OUT / "clone_fates.csv.gz")],
                step="gse253739_concordance",
                parameters=PARAMS,
                source_ids=[ACC],
            ),
            LEDGER,
        )
        print(conc.round(3).to_string(index=False))
        return 0
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(PARAMS["seed"])
    a = load_all()
    qc_metrics(a)
    flags = flag_low_quality(a.obs, "sample_id", PARAMS["qc_nmads"], PARAMS["max_mito_floor"])
    summ = qc_summary(a.obs, flags, "sample_id")
    summ = summ.join(
        a.obs.groupby("sample_id", observed=True)
        .clone_status.value_counts(normalize=True)
        .unstack()
        .add_prefix("clone_")
    )
    a = a[flags.qc_pass.to_numpy()].copy()
    Y, keep = downsample_cells(sp.csr_matrix(a.X), PARAMS["depth"], rng)
    summ["removed_below_depth"] = pd.Series(~keep, index=a.obs_names).groupby(a.obs.sample_id, observed=True).sum()
    a = a[keep].copy()
    summ["cells_analysed"] = a.obs.groupby("sample_id", observed=True).size()
    summ.to_csv(OUT / "qc_summary.csv")
    flags.attrs["thresholds"].to_csv(OUT / "qc_thresholds.csv", index=False)

    obs = a.obs.reset_index(drop=True)
    div = [
        {
            "sample_id": s,
            "first": o["first"].iloc[0],
            "second": o["second"].iloc[0],
            **diversity(clone_frequencies(o.clone_id)),
        }
        for s, o in obs.groupby("sample_id", observed=True)
    ]
    pd.DataFrame(div).to_csv(OUT / "clone_diversity.csv", index=False)

    gmask = np.asarray((Y > 0).mean(0)).ravel() >= PARAMS["min_detect_frac"]
    genes = a.var_names[gmask]
    expr = pd.DataFrame(log_normalize_fixed_depth(Y[:, gmask], PARAMS["depth"]), columns=genes)

    rows, gene_tables = [], []
    for first, second in itertools.product(DRUGS, DRUGS):
        m0 = ((obs["round"] == 1) & (obs["first"] == first)).to_numpy()
        m1 = ((obs["round"] == 2) & (obs["first"] == first) & (obs["second"] == second)).to_numpy()
        x0, x1 = expr.loc[m0], expr.loc[m1]
        c0 = pd.Series(obs.clone_id[m0].to_numpy(), dtype=object)
        c1 = pd.Series(obs.clone_id[m1].to_numpy(), dtype=object)
        d = decompose_shift(x0.reset_index(drop=True), c0, x1.reset_index(drop=True), c1, PARAMS["min_cells_per_clone"])
        row = {
            "first": first,
            "second": second,
            "same_drug": first == second,
            "n_cells_round1": int(m0.sum()),
            "n_cells_round2": int(m1.sum()),
            "n_shared_clones": int(d.n_shared_clones.iloc[0]),
            "shift_norm": float(np.linalg.norm(d.total)),
        }
        if row["n_shared_clones"] > 0:
            row.update({f"share_{k}": v for k, v in vector_shares(d).items()})
            row["shared_cell_frac_round1"] = float(d.shared_cell_fraction_0.iloc[0])
            row["shared_cell_frac_round2"] = float(d.shared_cell_fraction_1.iloc[0])
            if row["n_shared_clones"] >= 3:
                ci = clone_bootstrap_shares(
                    x0, c0.fillna(""), x1, c1.fillna(""), PARAMS["n_boot"], rng, PARAMS["min_cells_per_clone"]
                )
                for k in ["selection", "within_lineage"]:
                    row[f"share_{k}_int_low"] = float(ci.loc[0.025, k])
                    row[f"share_{k}_int_high"] = float(ci.loc[0.975, k])
        rows.append(row)
        gene_tables.append(d.assign(first=first, second=second))
        print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}))
    pd.DataFrame(rows).to_csv(OUT / "decomposition_summary.csv", index=False)
    pd.concat(gene_tables).to_csv(OUT / "decomposition_genes.csv.gz", index_label="gene")

    # clone-level fate concordance
    fates = fate_table(obs)
    fates.to_csv(OUT / "clone_fates.csv.gz", index=False)
    # own seeded stream, so the full run and --concordance-only give identical values
    conc = fate_concordance(fates, np.random.default_rng(PARAMS["seed"]))

    (OUT / "run_parameters.json").write_text(json.dumps({"parameters": PARAMS, "n_genes": len(genes)}, indent=2))
    for p in OUT.iterdir():
        if p.suffix in {".csv", ".gz", ".json"}:
            append_record(
                ProvenanceRecord.for_file(
                    p, inputs=[str(RAW_DIR / ACC)], step="gse253739_sequential", parameters=PARAMS, source_ids=[ACC]
                ),
                LEDGER,
            )
    with pd.option_context("display.width", 220):
        print(pd.DataFrame(div).round(2).to_string(index=False))
        print(conc.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
