"""GEO SOFT metadata retrieval and parsing (metadata only; no expression data)."""

from __future__ import annotations

import urllib.request
from collections import defaultdict

GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view=brief"


def fetch_soft(acc: str, targ: str = "all", timeout: int = 60) -> str:
    url = GEO_SOFT_URL.format(acc=acc, targ=targ)
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    if f"^SERIES = {acc}" not in text and "^SAMPLE" not in text:
        raise RuntimeError(f"{acc}: GEO response does not contain the expected records")
    return text


def parse_soft(text: str) -> tuple[dict[str, list[str]], list[dict[str, list[str]]]]:
    """Split SOFT text into series fields and per-sample field dicts (values kept as lists)."""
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
    return dict(series), samples


def sample_table(samples: list[dict[str, list[str]]]) -> list[dict[str, str]]:
    """Flatten samples into rows; 'key: value' characteristics become char_<key> columns."""
    rows = []
    for s in samples:
        row = {
            "accession": s["accession"][0],
            "title": "; ".join(s.get("title", [])),
            "library_strategy": "; ".join(s.get("library_strategy", [])),
            "supplementary_files": " | ".join(
                v for k, vals in s.items() if k.startswith("supplementary_file") for v in vals if v != "NONE"
            ),
        }
        for ch in s.get("characteristics_ch1", []):
            k, _, v = ch.partition(":")
            row[f"char_{k.strip().replace(' ', '_')}"] = v.strip()
        rows.append(row)
    return rows
