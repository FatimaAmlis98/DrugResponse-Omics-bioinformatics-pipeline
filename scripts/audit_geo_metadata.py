"""Fetch GEO series metadata (SOFT text, no expression data) and write per-sample tables.

Usage:
    python scripts/audit_geo_metadata.py GSE253739 GSE279162 ... [--out reports/data_audit/geo_sample_tables]

For each accession this writes:
    <out>/<GSE>_samples.csv   one row per GSM: title, characteristics, supplementary files
    <out>/<GSE>_series.txt    series title, summary, overall design, pubmed ids
and appends an entry (URL, UTC timestamp, SHA-256 of the SOFT text) to <out>/provenance.json.

Only small metadata files are downloaded. Standard library only.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

GEO_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view=brief"


def fetch(url: str, timeout: int = 60) -> str:
    """Download a URL as text, raising on HTTP errors."""
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_soft(text: str) -> tuple[dict[str, list[str]], list[dict[str, list[str]]]]:
    """Split a GEO SOFT text into series fields and a list of per-sample field dicts."""
    series: dict[str, list[str]] = defaultdict(list)
    samples: list[dict[str, list[str]]] = []
    current: dict[str, list[str]] | None = None
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            current = defaultdict(list)
            current["accession"] = [line.split("=", 1)[1].strip()]
            samples.append(current)
            continue
        if line.startswith("^SERIES"):
            current = None
            continue
        if not line.startswith("!") or "=" not in line:
            continue
        key, value = (part.strip() for part in line[1:].split("=", 1))
        if key.startswith("Series_"):
            series[key.removeprefix("Series_")].append(value)
        elif key.startswith("Sample_") and current is not None:
            current[key.removeprefix("Sample_")].append(value)
    return series, samples


def sample_rows(samples: list[dict[str, list[str]]]) -> list[dict[str, str]]:
    """Flatten sample dicts; characteristics 'key: value' pairs become their own columns."""
    rows = []
    for s in samples:
        row = {
            "accession": s["accession"][0],
            "title": "; ".join(s.get("title", [])),
            "source_name": "; ".join(s.get("source_name_ch1", [])),
            "library_strategy": "; ".join(s.get("library_strategy", [])),
            "description": "; ".join(s.get("description", [])),
            "supplementary_files": " | ".join(
                v for k, vals in s.items() if k.startswith("supplementary_file") for v in vals if v != "NONE"
            ),
        }
        for ch in s.get("characteristics_ch1", []):
            k, _, v = ch.partition(":")
            row[f"char_{k.strip().replace(' ', '_')}"] = v.strip()
        rows.append(row)
    return rows


def audit(acc: str, out: Path) -> dict:
    """Fetch, parse and save metadata for one GEO series; return its provenance record."""
    url = GEO_URL.format(acc=acc, targ="all")
    text = fetch(url)
    if f"^SERIES = {acc}" not in text:
        raise RuntimeError(f"{acc}: response does not contain the expected series record")
    series, samples = parse_soft(text)
    rows = sample_rows(samples)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(out / f"{acc}_samples.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, restval="")
        w.writeheader()
        w.writerows(rows)
    with open(out / f"{acc}_series.txt", "w") as f:
        for key in ("title", "summary", "overall_design", "pubmed_id", "type", "relation", "supplementary_file"):
            for v in series.get(key, []):
                f.write(f"{key}: {v}\n")
    return {
        "accession": acc,
        "source_url": url,
        "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "sha256_soft_text": hashlib.sha256(text.encode()).hexdigest(),
        "n_samples": len(rows),
    }


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accessions", nargs="+")
    p.add_argument("--out", default="reports/data_audit/geo_sample_tables", type=Path)
    args = p.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    prov_path = args.out / "provenance.json"
    prov = json.loads(prov_path.read_text()) if prov_path.exists() else {}
    failed = []
    for acc in args.accessions:
        try:
            prov[acc] = audit(acc, args.out)
            print(f"{acc}: {prov[acc]['n_samples']} samples")
        except Exception as e:  # report and continue; non-zero exit at the end
            print(f"{acc}: FAILED ({e})", file=sys.stderr)
            failed.append(acc)
    prov_path.write_text(json.dumps(prov, indent=2) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
