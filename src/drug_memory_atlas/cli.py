"""Command-line interface.

    python -m drug_memory_atlas.cli audit GSE145356 GSE279162
    python -m drug_memory_atlas.cli download --dataset GSE145356
    python -m drug_memory_atlas.cli harmonize --dataset GSE145356
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys

import pandas as pd

from .config import PROCESSED_DIR, RAW_DIR, REPORTS_DIR, datasets_config
from .data.download import download
from .data.geo import fetch_soft, parse_soft, sample_table
from .data.metadata import map_conditions
from .provenance import ProvenanceRecord, append_record

log = logging.getLogger("drug_memory_atlas")
GEO_TABLES = REPORTS_DIR / "data_audit" / "geo_sample_tables"
LEDGER = PROCESSED_DIR / "provenance.jsonl"


def cmd_audit(args: argparse.Namespace) -> int:
    GEO_TABLES.mkdir(parents=True, exist_ok=True)
    for acc in args.accessions:
        series, samples = parse_soft(fetch_soft(acc))
        rows = sample_table(samples)
        cols = list(dict.fromkeys(k for r in rows for k in r))
        with open(GEO_TABLES / f"{acc}_samples.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, restval="")
            w.writeheader()
            w.writerows(rows)
        print(f"{acc}: {len(rows)} samples; title: {series.get('title', ['?'])[0]}")
    return 0


def _sample_table(acc: str) -> pd.DataFrame:
    path = GEO_TABLES / f"{acc}_samples.csv"
    if not path.exists():
        raise SystemExit(f"{path} missing: run `audit {acc}` first")
    return pd.read_csv(path, dtype=str).fillna("")


def cmd_download(args: argparse.Namespace) -> int:
    """Download the per-sample supplementary files listed in GEO for one series."""
    acc = args.dataset
    if not acc.startswith("GSE"):
        raise SystemExit("download currently supports GEO series (GSE...) only")
    table = _sample_table(acc)
    dest = RAW_DIR / acc
    n = 0
    for _, row in table.iterrows():
        for url in filter(None, (u.strip() for u in row["supplementary_files"].split("|"))):
            res = download(url, dest, ledger=LEDGER, source_id=f"{acc}/{row['accession']}")
            n += 1
            print(f"{'downloaded' if res.downloaded else 'verified  '} {res.path.name} ({res.size / 1e6:.1f} MB)")
    print(f"{acc}: {n} files in {dest}")
    return 0


def cmd_harmonize(args: argparse.Namespace) -> int:
    acc = args.dataset
    cfg = datasets_config().get(acc)
    if cfg is None:
        raise SystemExit(f"{acc} has no entry in config/datasets.yaml")
    table = _sample_table(acc)[["accession", "title"]]
    harmonized = map_conditions(table, acc, cfg)
    out = PROCESSED_DIR / acc / "sample_metadata.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    harmonized.to_csv(out, index=False)
    append_record(
        ProvenanceRecord.for_file(
            out,
            inputs=[str(GEO_TABLES / f"{acc}_samples.csv"), "config/datasets.yaml"],
            step="harmonize_metadata",
            source_ids=[acc],
        ),
        LEDGER,
    )
    print(harmonized.groupby(["condition", "condition_class"], dropna=False).size().to_string())
    print(f"wrote {out}")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="drug_memory_atlas")
    p.add_argument("-v", "--verbose", action="store_true")
    sub = p.add_subparsers(dest="command", required=True)
    a = sub.add_parser("audit", help="fetch GEO metadata and write sample tables")
    a.add_argument("accessions", nargs="+")
    a.set_defaults(func=cmd_audit)
    d = sub.add_parser("download", help="download GEO supplementary files with checksums")
    d.add_argument("--dataset", required=True)
    d.set_defaults(func=cmd_download)
    h = sub.add_parser("harmonize", help="map samples to harmonized conditions")
    h.add_argument("--dataset", required=True)
    h.set_defaults(func=cmd_harmonize)
    args = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO if args.verbose else logging.WARNING, format="%(levelname)s %(message)s")
    try:
        return args.func(args)
    except Exception as e:  # show a clear message, keep the exit code non-zero
        log.error("%s failed: %s", args.command, e)
        if args.verbose:
            raise
        return 1


if __name__ == "__main__":
    sys.exit(main())


