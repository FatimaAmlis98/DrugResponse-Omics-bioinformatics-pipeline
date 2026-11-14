"""Sensitivity analyses for the GSE145356 persistence result.

Re-uses the DE tables from run_gse145356_persistence.py and recomputes the profile-level
projection (share of the CPT-11 DTP signature remaining) under alternative choices:

  1. gene-selection thresholds (|log2FC| and FDR for the treatment effect)
  2. leave-one-tumour-out (each of the 13 tumours in the four primary groups)
  3. alternative reference for the regrowth arm (DMSO + Saline pooled)
  4. other post-treatment arms projected onto the same signature:
     FOLFIRI regrowth (CPT-11 + 5-FU/LV, then withdrawn) and CPT-11 resistant (continuous, 7 months)
  5. split-sample check of selection bias: genes selected on 2 DTP vs 2 CTRL tumours,
     beta_treat re-estimated on the held-out tumours

Output: reports/statistical_results/GSE145356/sensitivity.csv
"""

from __future__ import annotations

import itertools
import sys

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from run_gse145356_persistence import LEDGER, OUT, load, log_cpm  # noqa: E402

from drug_memory_atlas.analysis.persistence import reversibility_summary  # noqa: E402
from drug_memory_atlas.provenance import ProvenanceRecord, append_record  # noqa: E402


def mean_diff(lc: pd.DataFrame, meta: pd.DataFrame, a: str | list[str], b: str | list[str]) -> pd.Series:
    a, b = ([a] if isinstance(a, str) else a), ([b] if isinstance(b, str) else b)
    return lc.loc[meta.index[meta.condition.isin(a)]].mean() - lc.loc[meta.index[meta.condition.isin(b)]].mean()


def main() -> int:
    counts, meta = load()
    lc_all = log_cpm(counts)
    de_t = pd.read_csv(OUT / "de_CPT_DTP_vs_CTRL.csv", index_col=0)
    rows = []

    def add(analysis: str, setting: str, genes: pd.Index, bt: pd.Series, bw: pd.Series, **extra):
        s = reversibility_summary(bt[genes].to_numpy(), bw[genes].to_numpy())
        rows.append({"analysis": analysis, "setting": setting, **s, **extra})

    def select(lfc: float, fdr: float) -> pd.Index:
        ok = (de_t.padj < fdr) & (de_t.log2FoldChange.abs() >= lfc) & ((de_t.log2FoldChange / de_t.lfcSE).abs() >= 3)
        return de_t.index[ok].intersection(lc_all.columns)

    base_genes = select(1.0, 0.05)
    bt = mean_diff(lc_all, meta, "CPT_DTP", "CTRL")
    bw = mean_diff(lc_all, meta, "CPT_REGROW", "DMSO")
    add("primary", "|LFC|>=1, FDR<0.05, |z|>=3", base_genes, bt, bw)

    # 1. thresholds
    for lfc, fdr in itertools.product([0.5, 1.0, 2.0], [0.01, 0.05, 0.1]):
        add("thresholds", f"|LFC|>={lfc}, FDR<{fdr}", select(lfc, fdr), bt, bw)

    # 2. leave one tumour out
    for gsm in meta.index[meta.condition.isin(["CPT_DTP", "CTRL", "CPT_REGROW", "DMSO"])]:
        m = meta.drop(gsm)
        add(
            "leave_one_out",
            f"drop {gsm} ({meta.loc[gsm, 'condition']})",
            base_genes,
            mean_diff(lc_all, m, "CPT_DTP", "CTRL"),
            mean_diff(lc_all, m, "CPT_REGROW", "DMSO"),
        )

    # 3. pooled vehicle for regrowth
    add(
        "reference",
        "regrowth vs DMSO+Saline",
        base_genes,
        bt,
        mean_diff(lc_all, meta, "CPT_REGROW", ["DMSO", "SALINE"]),
    )

    # 4. other arms on the same signature
    add("other_arm", "FOLFIRI regrowth vs Saline", base_genes, bt, mean_diff(lc_all, meta, "FOLFIRI_REGROW", "SALINE"))
    add(
        "other_arm",
        "CPT-11 resistant (continuous) vs DMSO",
        base_genes,
        bt,
        mean_diff(lc_all, meta, "CPT_RESIST", "DMSO"),
    )
    add(
        "other_arm",
        "negative control: DMSO vs Saline (both vehicle)",
        base_genes,
        bt,
        mean_diff(lc_all, meta, "DMSO", "SALINE"),
    )

    # 5. split-sample selection: select on 2 vs 2, estimate beta_treat on held-out 1 DTP vs 2 CTRL
    dtp = list(meta.index[meta.condition == "CPT_DTP"])
    ctrl = list(meta.index[meta.condition == "CTRL"])
    for d_sel in itertools.combinations(dtp, 2):
        for c_sel in itertools.combinations(ctrl, 2):
            d_hold = [x for x in dtp if x not in d_sel]
            c_hold = [x for x in ctrl if x not in c_sel]
            sel_diff = lc_all.loc[list(d_sel)].mean() - lc_all.loc[list(c_sel)].mean()
            genes = sel_diff.index[(sel_diff.abs() >= 1.0) & (de_t.reindex(sel_diff.index).baseMean > 10)]
            bt_hold = lc_all.loc[d_hold].mean() - lc_all.loc[c_hold].mean()
            add("split_sample", f"select {len(d_sel)}v{len(c_sel)}; estimate on held-out", genes, bt_hold, bw)

    df = pd.DataFrame(rows)
    path = OUT / "sensitivity.csv"
    df.to_csv(path, index=False)
    append_record(
        ProvenanceRecord.for_file(path, inputs=[str(OUT)], step="gse145356_sensitivity", source_ids=["GSE145356"]),
        LEDGER,
    )
    summ = df.groupby("analysis")[["projection", "residual_fraction", "cosine", "n_genes"]].agg(
        ["min", "median", "max"]
    )
    with pd.option_context("display.width", 200, "display.precision", 3):
        print(summ)
        print(
            df[df.analysis.isin(["primary", "reference", "other_arm"])][["setting", "projection", "cosine", "n_genes"]]
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
