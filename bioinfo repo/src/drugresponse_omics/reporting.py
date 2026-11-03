"""Automated summary report: every number is read from a result table at run time.

`drugresponse-omics report` writes results/reports/pipeline_summary.md. The manuscript
quotes numbers from this file (or the underlying tables), never from memory.
"""

from __future__ import annotations

import json
from datetime import UTC, datetime
from typing import Any

import pandas as pd

from . import __version__
from .config import ProjectConfig


def _fmt(x: Any, nd: int = 3) -> str:
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def build_summary(cfg: ProjectConfig) -> str:
    t = cfg.path("tables")
    lines = ["# DrugResponse-Omics pipeline summary",
             "",
             f"Generated {datetime.now(UTC):%Y-%m-%d %H:%M} UTC by drugresponse-omics "
             f"{__version__}. All values are read from `results/tables/` at generation time.",
             ""]
    man = pd.read_csv(cfg.path("manifest"))
    lines += ["## Data provenance", "",
              "| dataset | file | release | bytes | sha256 (first 12) |", "|---|---|---|---|---|"]
    for _, r in man.iterrows():
        lines.append(f"| {r.dataset} | {r.file_key} | {r.release} | {r.size_bytes} | "
                     f"{str(r.sha256)[:12]} |")
    cov = pd.read_csv(t / "drug_coverage.csv")
    lines += ["", "## Feasibility (breast lines with response and expression)", "",
              "| screen | drug | compound | relation | lines | target met |",
              "|---|---|---|---|---|---|"]
    for _, r in cov.iterrows():
        lines.append(f"| {r.dataset} | {r.drug} | {r.compound} | {r.relation} | "
                     f"{r.n_breast_with_expression} | {r.meets_target} |")
    bs = pd.read_csv(t / "biomarker_summary.csv")
    lines += ["", "## Discovery (GDSC2)", "",
              "| drug | lines | genes tested | hits FDR<0.10 | min FDR LN_IC50 | min FDR AUC |"
              " signature basis |", "|---|---|---|---|---|---|---|"]
    for _, r in bs.iterrows():
        lines.append(f"| {r.drug} | {r.n_cell_lines} | {r.genes_tested} | "
                     f"{r.n_discovery_hits} | {_fmt(r.min_fdr_ln_ic50)} | "
                     f"{_fmt(r.min_fdr_auc)} | {r.signature_basis} |")
    lock = json.loads((t / "signature_lock.json").read_text())
    lines += ["", f"Signature lock SHA256: `{lock['sha256_drug_gene_direction']}` "
                  f"({lock['locked_utc']})."]
    ps = pd.read_csv(t / "pathway_summary.csv")
    pre = ps[(ps.analysis == "prerank") & (ps.collection == "Hallmark")]
    lines += ["", "## Pathways (Hallmark prerank; sets FDR<0.25 / FDR<0.05)", "",
              "| drug | ranking | sets tested | FDR<0.25 | FDR<0.05 |", "|---|---|---|---|---|"]
    for _, r in pre.iterrows():
        lines.append(f"| {r.drug} | {r.ranking} | {r.n_sets_tested} | {r.n_fdr25} | "
                     f"{r.n_fdr05} |")
    sig = pd.read_csv(t / "signature_replication.csv")
    s = sig[(sig.ctrp_outcome == "auc_full")]
    lines += ["", "## Cross-screen replication (CTRP, full-range AUC)", "",
              "| drug | CTRP compound | line set | n | signature ρ | one-sided p |",
              "|---|---|---|---|---|---|"]
    for _, r in s.iterrows():
        lines.append(f"| {r.drug} | {r.ctrp_compound} | {r.line_set} | {r.n_lines} | "
                     f"{_fmt(r.signature_rho)} | {_fmt(r.signature_p_one_sided, 4)} |")
    h1 = pd.read_csv(t / "h1_gene_vs_pathway_test.csv")
    lines += ["", "## Primary hypothesis H1 (pathway > gene reproducibility)", "",
              "| drug | r_gene | r_pathway | Δ | 95 % CI | random-set median r | supported |",
              "|---|---|---|---|---|---|---|"]
    for _, r in h1.iterrows():
        lines.append(f"| {r.drug} | {_fmt(r.r_gene)} | {_fmt(r.r_pathway_hallmark)} | "
                     f"{_fmt(r.delta)} | {_fmt(r.delta_ci_low)} to {_fmt(r.delta_ci_high)} | "
                     f"{_fmt(r.null_r_random_sets_median)} | {r.H1_supported} |")
    cl = pd.read_csv(t / "clinical_validation.csv")
    c = cl[(cl.score == "locked_signature") & cl.subset.eq("all")]
    lines += ["", "## Clinical cohorts (locked signature; regimen-level association)", "",
              "| cohort | signature | n (pCR) | AUROC (95 % CI) | ER-adjusted OR (p) |"
              " score vs ER AUROC |", "|---|---|---|---|---|---|"]
    for _, r in c.iterrows():
        lines.append(f"| {r.accession} | {r.drug_signature} | {int(r.n)} ({int(r.n_pcr)}) | "
                     f"{_fmt(r.auroc)} ({_fmt(r.auroc_ci_low)}–{_fmt(r.auroc_ci_high)}) | "
                     f"{_fmt(r.er_adj_or_per_sd)} ({_fmt(r.er_adj_p_value)}) | "
                     f"{_fmt(r.score_vs_er_auroc)} |")
    lines += ["", "Interpretation and caveats: see `results/reports/*.md` and "
                  "`docs/clinical_validation_report.md`.", ""]
    return "\n".join(lines)


def write_summary(cfg: ProjectConfig) -> None:
    out = cfg.path("reports") / "pipeline_summary.md"
    out.write_text(build_summary(cfg))
