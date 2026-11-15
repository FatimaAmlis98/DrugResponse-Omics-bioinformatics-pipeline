"""Provenance manifest for every downloaded data file.

One row per file: dataset, file key, source URL, release, UTC download time, size,
SHA256 and licence note. Downstream steps call :func:`require_in_manifest` so that
no analysis runs on a file whose provenance is unknown or whose checksum changed.
"""

from __future__ import annotations

import hashlib
import logging
from dataclasses import asdict, dataclass
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

MANIFEST_COLUMNS = [
    "dataset",
    "file_key",
    "source_url",
    "release",
    "local_path",
    "download_utc",
    "size_bytes",
    "sha256",
    "license",
    "notes",
]


@dataclass
class ManifestEntry:
    dataset: str
    file_key: str
    source_url: str
    release: str
    local_path: str
    download_utc: str
    size_bytes: int
    sha256: str
    license: str
    notes: str = ""


def sha256sum(path: Path, chunk_size: int = 1 << 20) -> str:
    """Return the hex SHA256 digest of a file, streaming it in chunks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_manifest(manifest_path: Path) -> pd.DataFrame:
    """Read the manifest, returning an empty frame with the right columns if absent."""
    if not Path(manifest_path).exists():
        return pd.DataFrame(columns=MANIFEST_COLUMNS)
    return pd.read_csv(manifest_path, dtype=str).fillna("")


def upsert_entry(manifest_path: Path, entry: ManifestEntry) -> pd.DataFrame:
    """Insert or replace the row for (dataset, file_key) and write the manifest."""
    manifest = read_manifest(manifest_path)
    mask = (manifest["dataset"] == entry.dataset) & (manifest["file_key"] == entry.file_key)
    manifest = manifest.loc[~mask]
    row = pd.DataFrame([{k: str(v) for k, v in asdict(entry).items()}])
    manifest = pd.concat([manifest, row], ignore_index=True)[MANIFEST_COLUMNS]
    manifest = manifest.sort_values(["dataset", "file_key"]).reset_index(drop=True)
    Path(manifest_path).parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(manifest_path, index=False)
    logger.info("Manifest updated: %s/%s", entry.dataset, entry.file_key)
    return manifest


def require_in_manifest(
    manifest_path: Path, dataset: str, file_key: str, root: Path, verify_checksum: bool = True
) -> Path:
    """Return the local path of a registered file, or raise if it is unregistered/changed."""
    manifest = read_manifest(manifest_path)
    rows = manifest[(manifest["dataset"] == dataset) & (manifest["file_key"] == file_key)]
    if rows.empty:
        raise FileNotFoundError(
            f"{dataset}/{file_key} is not in the data manifest ({manifest_path}). "
            "Run `drugresponse-omics acquire` first; analyses never use unregistered files."
        )
    row = rows.iloc[0]
    local = Path(root) / row["local_path"]
    if not local.exists():
        raise FileNotFoundError(f"Registered file is missing on disk: {local}")
    if verify_checksum:
        actual = sha256sum(local)
        if actual != row["sha256"]:
            raise ValueError(
                f"Checksum mismatch for {local}: manifest {row['sha256']}, file {actual}. "
                "The file changed after download; re-acquire it."
            )
    return local
