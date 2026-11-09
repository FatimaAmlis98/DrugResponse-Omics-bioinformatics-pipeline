"""Machine-readable provenance records for downloads and derived outputs."""

from __future__ import annotations

import hashlib
import json
import platform
import sys
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from . import __version__


def sha256_file(path: Path, block: int = 1 << 20) -> str:
    """SHA-256 hex digest of a file, read in blocks."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(block), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


@dataclass
class ProvenanceRecord:
    """Where an output came from and how it was produced."""

    output: str
    inputs: list[str]
    step: str
    parameters: dict[str, Any] = field(default_factory=dict)
    source_ids: list[str] = field(default_factory=list)
    output_sha256: str | None = None
    created_utc: str = field(default_factory=utc_now)
    package_version: str = __version__
    python_version: str = field(default_factory=lambda: sys.version.split()[0])
    platform: str = field(default_factory=platform.platform)

    @classmethod
    def for_file(cls, output: Path, **kwargs: Any) -> ProvenanceRecord:
        """Build a record for an existing output file, hashing it."""
        if not output.exists():
            raise FileNotFoundError(f"cannot record provenance for missing output {output}")
        return cls(output=str(output), output_sha256=sha256_file(output), **kwargs)


def append_record(record: ProvenanceRecord, ledger: Path) -> None:
    """Append a record to a JSON-lines ledger (one JSON object per line)."""
    ledger.parent.mkdir(parents=True, exist_ok=True)
    with open(ledger, "a") as f:
        f.write(json.dumps(asdict(record), sort_keys=True) + "\n")


def read_ledger(ledger: Path) -> list[dict[str, Any]]:
    if not ledger.exists():
        return []
    return [json.loads(line) for line in ledger.read_text().splitlines() if line.strip()]
