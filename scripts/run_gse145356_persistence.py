"""Gene-level persistence and profile-level reversibility in GSE145356 (CRC PDX, bulk RNA-seq).

Design (config/datasets.yaml, dataset_feasibility_report.md):
  treatment effect  beta_treat = CPT_DTP    vs CTRL  (batch A, n=3 vs 4; on CPT-11, day 28)
  withdrawal effect beta_wd    = CPT_REGROW vs DMSO  (batch B, n=3 vs 3; after CPT-11 stopped)
Each effect is estimated within its own batch against its own vehicle (DMSO both), so an additive
batch shift cancels. This assumes batch does not interact with treatment; it cannot be tested here.

Outputs (reports/statistical_results/GSE145356/):
  de_<contrast>.csv, persistence_genes.csv, reversibility_summary.csv, run_parameters.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from drug_memory_atlas.analysis.differential_expression import read_htseq_counts, run_deseq
from drug_memory_atlas.analysis.persistence import classify_persistence, persistence_ratio, reversibility_summary
from drug_memory_atlas.config import PROCESSED_DIR, RAW_DIR, REPORTS_DIR
from drug_memory_atlas.provenance import ProvenanceRecord, append_record
from drug_memory_atlas.statistics.bootstrap import replicate_bootstrap_ci

ACC = "GSE145356"
PARAMS = {
    "treat_contrast": ["CPT_DTP", "CTRL"],
    "withdrawal_contrast": ["CPT_REGROW", "DMSO"],
    "secondary_contrasts": [["FOLFIRI_REGROW", "SALINE"], ["CPT_RESIST", "DMSO"], ["DMSO", "SALINE"]],
    "min_count": 10,
    "treat_padj": 0.05,
    "min_abs_lfc_treat": 1.0,
    "min_z_treat": 3.0,
    "persistent_at": 0.5,
    "reversed_below": 0.2,
    "n_boot": 2000,
    "seed": 20261103,
}
OUT = REPORTS_DIR / "statistical_results" / ACC
LEDGER = PROCESSED_DIR / "provenance.jsonl"


def load() -> tuple[pd.DataFrame, pd.DataFrame]:
    meta = pd.read_csv(PROCESSED_DIR / ACC / "sample_metadata.csv").set_index("sample_id")
    files = {p.name.split("_")[0]: p for p in (RAW_DIR / ACC).glob("GSM*_htseqReadCounts.txt.gz")}
    missing = set(meta.index) - set(files)
    if missing:
        raise SystemExit(f"missing count files for {sorted(missing)}; run the download step")
    counts = pd.DataFrame({gsm: read_htseq_counts(files[gsm]) for gsm in meta.index}).T
    return counts, meta


def log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    return np.log2(counts.div(counts.sum(axis=1), axis=0) * 1e6 + 1)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    counts, meta = load()
    written = []

    def de(test: str, ref: str) -> pd.DataFrame:
        res = run_deseq(counts, meta, "condition", test, ref, min_count=PARAMS["min_count"])
        path = OUT / f"de_{test}_vs_{ref}.csv"
        res.to_csv(path, index_label="gene_id")
        written.append(path)
        print(f"{test} vs {ref}: {int((res.padj < 0.05).sum())} genes padj<0.05 of {len(res)} tested")
        return res

    t = de(*PARAMS["treat_contrast"])
    w = de(*PARAMS["withdrawal_contrast"])
    for test, ref in PARAMS["secondary_contrasts"]:
        de(test, ref)

    genes = t.index.intersection(w.index)
    df = pd.DataFrame(
        {
            "beta_treat": t.loc[genes, "log2FoldChange"],
            "se_treat": t.loc[genes, "lfcSE"],
            "padj_treat": t.loc[genes, "padj"],
            "beta_wd": w.loc[genes, "log2FoldChange"],
            "se_wd": w.loc[genes, "lfcSE"],
            "padj_wd": w.loc[genes, "padj"],
        }
    )
    df["persistence_ratio"] = persistence_ratio(
        df.beta_treat, df.beta_wd, df.se_treat, PARAMS["min_abs_lfc_treat"], PARAMS["min_z_treat"]
    )
    responsive = (df.padj_treat < PARAMS["treat_padj"]) & df.persistence_ratio.notna()
    df.loc[~responsive, "persistence_ratio"] = np.nan
    df["persistence_call"] = classify_persistence(df.persistence_ratio, PARAMS["persistent_at"], PARAMS["reversed_below"])
    # A 'persistent' call additionally needs the withdrawal effect itself to be significant and same-signed.
    df["withdrawal_significant_same_sign"] = (df.padj_wd < 0.05) & (np.sign(df.beta_wd) == np.sign(df.beta_treat))
    path = OUT / "persistence_genes.csv"
    df.sort_values("persistence_ratio", ascending=False).to_csv(path, index_label="gene_id")
    written.append(path)

    # Profile-level reversibility over treatment-responsive genes, with tumour-level bootstrap.
    resp_genes = df.index[responsive]
    lc = log_cpm(counts)[resp_genes]
    groups = {c: lc.loc[meta.index[meta.condition == c]].to_numpy() for c in ["CPT_DTP", "CTRL", "CPT_REGROW", "DMSO"]}

    def stat_factory(key: str):
        def stat(g: dict[str, np.ndarray]) -> float:
            bt = g["CPT_DTP"].mean(0) - g["CTRL"].mean(0)
            bw = g["CPT_REGROW"].mean(0) - g["DMSO"].mean(0)
            return reversibility_summary(bt, bw)[key]

        return stat

    rows = []
    for key in ["projection", "residual_fraction", "cosine"]:
        point, lo, hi = replicate_bootstrap_ci(groups, stat_factory(key), PARAMS["n_boot"], seed=PARAMS["seed"])
        rows.append({"metric": key, "estimate": point, "ci_low": lo, "ci_high": hi})
    summary = pd.DataFrame(rows)
    summary["n_genes"] = len(resp_genes)
    summary["scale"] = "log2 CPM, group-mean differences"
    path = OUT / "reversibility_summary.csv"
    summary.to_csv(path, index=False)
    written.append(path)

    calls = df.persistence_call[responsive].value_counts().to_dict()
    run = {
        "parameters": PARAMS,
        "n_treatment_responsive_genes": int(responsive.sum()),
        "persistence_calls": calls,
        "persistent_with_significant_withdrawal_effect": int(
            ((df.persistence_call == "persistent") & df.withdrawal_significant_same_sign).sum()
        ),
        "notes": [
            "beta_treat and beta_wd come from different sequencing batches, each vs its own DMSO vehicle",
            "gene selection and beta_treat use the same data: |beta_treat| is inflated for selected genes "
            "(winner's curse), which biases persistence ratios downward (conservative for persistence claims)",
            "regrowth harvest time after withdrawal is not documented (regrowth began 31-44 days after stopping)",
        ],
    }
    path = OUT / "run_parameters.json"
    path.write_text(json.dumps(run, indent=2) + "\n")
    written.append(path)
    for p in written:
        append_record(
            ProvenanceRecord.for_file(
                p,
                inputs=[str(RAW_DIR / ACC), str(PROCESSED_DIR / ACC / "sample_metadata.csv")],
                step="gse145356_persistence",
                parameters=PARAMS,
                source_ids=[ACC],
            ),
            LEDGER,
        )
    print(summary.to_string(index=False))
    print(json.dumps({k: run[k] for k in list(run)[1:4]}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
