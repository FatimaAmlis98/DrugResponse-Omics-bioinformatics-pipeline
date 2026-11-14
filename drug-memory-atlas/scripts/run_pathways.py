"""Pathway-level persistence across studies (MSigDB Hallmark 2024.1, preranked GSEA).

Rankings (gene-level effect sizes; one GSEA per ranking, FDR within ranking):
  GSE145356 (CRC PDX, bulk):  DESeq2 Wald statistic, CPT_DTP vs CTRL (treat) and CPT_REGROW vs DMSO (wd)
  Oliveira 2025 (CRC organoid): beta_treat / beta_wd per drug (depth-equalised log means)
  GSE279162 (melanoma): post-withdrawal vs naive total shift and its within-lineage component
                        (cisplatin, doxorubicin); no on-drug sample, so only 'post-withdrawal altered'

Cross-study evidence per pathway (analysis/evidence.py rules): a pathway persistent in the PDX (E3,
replicated) and in the organoids (E2), which come from independent labs, reaches E4; with lineage
support from the organoid decomposition it is labelled E5-eligible only if the within-lineage
component is itself enriched in the same direction. The melanoma results are reported alongside
as post-withdrawal-only evidence (no treatment-phase contrast).

Outputs: reports/statistical_results/pathways/
"""

from __future__ import annotations

import gzip
import json
import sys

import numpy as np
import pandas as pd

from drug_memory_atlas.analysis.evidence import StudyEvidence, overall_level
from drug_memory_atlas.analysis.pathways import (
    classify_pathway_persistence,
    load_gmt,
    prerank,
    residualize_by_expression,
)
from drug_memory_atlas.config import DATA_DIR, PROCESSED_DIR, RAW_DIR, REPORTS_DIR
from drug_memory_atlas.data.download import download
from drug_memory_atlas.provenance import ProvenanceRecord, append_record

GMT_URL = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt"
OUT = REPORTS_DIR / "statistical_results" / "pathways"
RES = REPORTS_DIR / "statistical_results"
LEDGER = PROCESSED_DIR / "provenance.jsonl"
PARAMS = {
    "expression_residualized": True,
    "universe": "Hallmark genes only (D16)",
    "residual_bins": 20,
    "permutations": 1000,
    "min_size": 15,
    "max_size": 500,
    "fdr": 0.05,
    "seed": 20261103,
}


def ensembl_to_symbol() -> pd.Series:
    """Ensembl gene ID -> symbol from the 10x feature table (GENCODE-based) of GSE279162."""
    f = next((RAW_DIR / "GSE279162").glob("*Naive1_filtered_features.tsv.gz"))
    with gzip.open(f, "rt") as fh:
        t = pd.read_csv(fh, sep="\t", header=None, names=["id", "symbol", "type"])
    t = t[t.type == "Gene Expression"]
    return t.drop_duplicates("id").set_index("id").symbol


def gsea(ranking: pd.Series, sets) -> pd.DataFrame:
    """Preranked GSEA within the Hallmark gene universe (decision D16).

    Ranking against all genes compares annotated program genes with many unannotated ones (non-coding,
    pseudogenes) that do not share the global repression seen on CPT-11, so almost every Hallmark set
    looked down-regulated even after expression matching. Restricting the ranking to genes in any
    Hallmark set asks whether a program changes more than other annotated programs.
    """
    universe = {g for genes in sets.values() for g in genes}
    r = ranking[ranking.index.isin(universe)]
    return prerank(r, sets, PARAMS["seed"], PARAMS["permutations"], PARAMS["min_size"], PARAMS["max_size"])


def global_program_shift(ranking: pd.Series, sets) -> dict[str, float]:
    """Median expression-residualised statistic of Hallmark genes vs all other genes (global question)."""
    universe = {g for genes in sets.values() for g in genes}
    inside = ranking.index.isin(universe)
    return {
        "median_hallmark_genes": float(ranking[inside].median()),
        "median_other_genes": float(ranking[~inside].median()),
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    gmt = download(GMT_URL, DATA_DIR / "external" / "msigdb", ledger=LEDGER, source_id="MSigDB:H:2024.1")
    sets = load_gmt(gmt.path)
    tables, written = {}, []

    # 1. CRC PDX (bulk)
    sym = ensembl_to_symbol()
    t = pd.read_csv(RES / "GSE145356" / "de_CPT_DTP_vs_CTRL.csv", index_col=0)
    w = pd.read_csv(RES / "GSE145356" / "de_CPT_REGROW_vs_DMSO.csv", index_col=0)
    # expression-matched rankings (see residualize_by_expression): DTP shows a global expression-dependent shift
    rt = residualize_by_expression(t["stat"], np.log10(t["baseMean"] + 1))
    rw = residualize_by_expression(w["stat"], np.log10(w["baseMean"] + 1))
    rt = rt.rename(index=sym).loc[lambda s: s.index.isin(sym.values)]
    rw = rw.rename(index=sym).loc[lambda s: s.index.isin(sym.values)]
    glob = {"PDX_CPT11_on_drug": global_program_shift(rt, sets), "PDX_CPT11_regrowth": global_program_shift(rw, sets)}
    (OUT / "global_program_shift.json").write_text(json.dumps(glob, indent=2))
    written.append(OUT / "global_program_shift.json")
    tables["PDX_CPT11"] = classify_pathway_persistence(gsea(rt, sets), gsea(rw, sets), PARAMS["fdr"])

    # 2. CRC organoids, per drug
    full_path = RES / "Oliveira2025" / "full_effects.csv.gz"
    if not full_path.exists():
        raise SystemExit(f"{full_path} missing: rerun scripts/run_oliveira_persistence.py")
    full = pd.read_csv(full_path)
    for d, sub in full.groupby("drug"):
        sub = sub.set_index("gene")
        tables[f"Organoid_{d}"] = classify_pathway_persistence(
            gsea(residualize_by_expression(sub.beta_treat, sub.mean_ref), sets),
            gsea(residualize_by_expression(sub.beta_wd, sub.mean_ref), sets),
            PARAMS["fdr"],
        )

    # 3. Melanoma post-withdrawal arms (no on-drug sample)
    dec = pd.read_csv(RES / "GSE279162" / "decomposition_genes.csv.gz", index_col=0)
    for arm in ["Cisplatin", "Doxorubicin"]:
        sub = dec[dec.comparison == arm]
        tot = gsea(residualize_by_expression(sub["total"], sub["mean_ref"]), sets)
        wl = gsea(residualize_by_expression(sub["within_lineage"], sub["mean_ref"]), sets)
        df = tot[["nes", "fdr"]].add_suffix("_wd").join(wl[["nes", "fdr"]].add_suffix("_within_lineage"))
        df["call"] = np.where(df.fdr_wd < PARAMS["fdr"], "post_withdrawal_altered", "none")
        tables[f"Melanoma_{arm}"] = df

    for name, df in tables.items():
        p = OUT / f"gsea_{name}.csv"
        df.to_csv(p, index_label="pathway")
        written.append(p)

    # cross-study matrix and evidence levels (CRC studies have treatment + withdrawal contrasts)
    calls = pd.DataFrame({k: v["call"] for k, v in tables.items()})
    calls.to_csv(OUT / "pathway_calls_matrix.csv", index_label="pathway")
    written.append(OUT / "pathway_calls_matrix.csv")
    ev_rows = []
    organoid_cols = [c for c in calls if c.startswith("Organoid_")]
    for pw in calls.index:
        evid = []
        c = calls.loc[pw]
        evid.append(
            StudyEvidence(
                "PDX_CPT11",
                "CRC_PDX_Rehman",
                True,
                c["PDX_CPT11"] != "none" and c["PDX_CPT11"] != "post_withdrawal_only",
                True,
                c["PDX_CPT11"] == "persistent",
                3,
                True,
                True,
                direction=int(np.sign(tables["PDX_CPT11"].loc[pw, "nes_treat"]))
                if pw in tables["PDX_CPT11"].index
                else 0,
            )
        )
        for oc in organoid_cols:
            evid.append(
                StudyEvidence(
                    oc,
                    "CRC_organoid_Oliveira",
                    True,
                    c[oc] not in ("none", "post_withdrawal_only"),
                    True,
                    c[oc] == "persistent",
                    1,
                    True,
                    True,
                    direction=int(np.sign(tables[oc].loc[pw, "nes_treat"])) if pw in tables[oc].index else 0,
                )
            )
        # Only studies with a treatment-associated change for this pathway are evidence about its
        # persistence; a pathway with no treatment effect anywhere is 'n/a', not E0 (E0 = bad data).
        evid = [e for e in evid if e.treatment_significant]
        if evid:
            level, why = overall_level(evid)
            label = f"E{level}"
        else:
            label, why = "n/a", "no treatment-associated change in any CRC study"
        if label in ("E4", "E5"):
            why += "; NOTE: different drugs across studies (CPT-11 in PDX vs targeted inhibitors in organoids)"
        ev_rows.append(
            {
                "pathway": pw,
                "evidence_level": label,
                "justification": why,
                "nes_treat_PDX": tables["PDX_CPT11"].loc[pw, "nes_treat"]
                if pw in tables["PDX_CPT11"].index
                else np.nan,
                "nes_wd_PDX": tables["PDX_CPT11"].loc[pw, "nes_wd"] if pw in tables["PDX_CPT11"].index else np.nan,
                "persistent_in": ";".join(k for k in ["PDX_CPT11", *organoid_cols] if c[k] == "persistent"),
                "melanoma_post_withdrawal_altered": ";".join(
                    k for k in calls if k.startswith("Melanoma_") and c[k] == "post_withdrawal_altered"
                ),
            }
        )
    ev = pd.DataFrame(ev_rows).sort_values("evidence_level", ascending=False)
    ev.to_csv(OUT / "pathway_evidence_levels.csv", index=False)
    written.append(OUT / "pathway_evidence_levels.csv")
    (OUT / "run_parameters.json").write_text(
        json.dumps({"parameters": PARAMS, "gene_sets": GMT_URL, "gene_sets_sha256": gmt.sha256}, indent=2)
    )
    for p in written:
        append_record(
            ProvenanceRecord.for_file(
                p,
                inputs=[str(RES), GMT_URL],
                step="pathways",
                parameters=PARAMS,
                source_ids=["GSE145356", "zenodo:11058999", "GSE279162"],
            ),
            LEDGER,
        )
    print(calls.apply(pd.Series.value_counts).fillna(0).astype(int).to_string())
    print(ev.evidence_level.value_counts().to_string())
    with pd.option_context("display.width", 250, "display.max_colwidth", 60):
        print(ev[ev.evidence_level.isin(["E4", "E5"])].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
