"""Command-line interface.

    drugresponse-omics acquire  [--dataset NAME ...] [--allow-large]
    drugresponse-omics manifest
    drugresponse-omics audit
    drugresponse-omics preprocess
    drugresponse-omics discover
    drugresponse-omics pathways
    drugresponse-omics validate
    drugresponse-omics robustness
    drugresponse-omics clinical
    drugresponse-omics report

Or run everything with Snakemake: snakemake -s workflows/Snakefile --cores 4
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

from .acquisition import acquire_all
from .config import load_config, setup_logging
from .data_manifest import read_manifest

logger = logging.getLogger("drugresponse_omics")


def _parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="drugresponse-omics")
    p.add_argument("--config", default="config/project.yaml", type=Path,
                   help="Path to project.yaml (default: config/project.yaml)")
    p.add_argument("-v", "--verbose", action="store_true")
    sub = p.add_subparsers(dest="command", required=True)
    a = sub.add_parser("acquire", help="Download configured datasets and update the manifest")
    a.add_argument("--dataset", action="append", help="Only this dataset (repeatable)")
    a.add_argument("--allow-large", action="store_true",
                   help="Permit files above acquisition.large_file_threshold_mb")
    sub.add_parser("manifest", help="Print the data manifest")
    sub.add_parser("audit", help="Run the Phase 2 feasibility audit")
    sub.add_parser("preprocess", help="Phase 3: harmonised expression/response inputs + QC")
    sub.add_parser("discover", help="Phase 4: biomarker discovery and signature lock")
    sub.add_parser("pathways", help="Phase 5: pathway enrichment and single-sample scores")
    sub.add_parser("validate", help="Phase 6: cross-screen replication in CTRP")
    sub.add_parser("robustness", help="Phase 7: robustness, stability and H1 test")
    sub.add_parser("clinical", help="Phase 8: locked-signature transport to GEO cohorts")
    sub.add_parser("report", help="Write results/reports/pipeline_summary.md from tables")
    return p


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    cfg = load_config(args.config)
    setup_logging(logging.DEBUG if args.verbose else logging.INFO,
                  cfg.path("logs") / f"{args.command}.log")

    if args.command == "acquire":
        results = acquire_all(cfg, datasets=args.dataset, allow_large=args.allow_large)
        df = pd.DataFrame(results)
        print(df[["dataset", "file_key", "status"]].to_string(index=False))
        return 0 if (df["status"] == "ok").all() else 2
    if args.command == "manifest":
        print(read_manifest(cfg.path("manifest")).to_string(index=False))
        return 0
    if args.command == "audit":
        from .audit import run_audit

        try:
            run_audit(cfg)
        except FileNotFoundError as exc:
            logger.error("Audit cannot run: %s", exc)
            return 3
        return 0
    if args.command == "preprocess":
        from .preprocess_stage import run_preprocess

        try:
            run_preprocess(cfg)
        except FileNotFoundError as exc:
            logger.error("Preprocessing cannot run: %s", exc)
            return 3
        return 0
    if args.command == "discover":
        from .biomarker_discovery import run_discovery

        run_discovery(cfg)
        return 0
    if args.command == "pathways":
        from .pathway_analysis import run_pathways

        run_pathways(cfg)
        return 0
    if args.command == "validate":
        from .validation import run_validation

        run_validation(cfg)
        return 0
    if args.command == "robustness":
        from .robustness import run_robustness

        run_robustness(cfg)
        return 0
    if args.command == "clinical":
        from .clinical_validation import run_clinical

        run_clinical(cfg)
        return 0
    if args.command == "report":
        from .reporting import write_summary

        write_summary(cfg)
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
