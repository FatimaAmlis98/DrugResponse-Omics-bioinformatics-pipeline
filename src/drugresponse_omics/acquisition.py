"""Dataset acquisition with retries, size checks, integrity checks and provenance logging.

Design rules
------------
* Downloads go to ``<dest>.part`` and are renamed only after the byte count matches the
  server's ``Content-Length`` (when given). An incomplete download raises; it never
  silently continues.
* Files larger than ``large_file_threshold_mb`` require ``allow_large=True``.
* Every attempt (success or failure) is appended to an acquisition log so that blocked
  or failed downloads are reported, not hidden.
* Successful downloads are registered in the data manifest with SHA256.
"""

from __future__ import annotations

import csv
import io
import logging
import re
import time
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import requests

from .config import ProjectConfig
from .data_manifest import ManifestEntry, sha256sum, upsert_entry

logger = logging.getLogger(__name__)

ATTEMPT_LOG_COLUMNS = [
    "timestamp_utc",
    "dataset",
    "file_key",
    "url",
    "status",
    "http_status",
    "size_bytes",
    "detail",
]


class AcquisitionError(RuntimeError):
    """Raised when a file cannot be downloaded completely."""


class ApprovalRequired(AcquisitionError):
    """Raised when a file exceeds the size threshold and approval was not given."""


@dataclass
class DownloadResult:
    path: Path
    size_bytes: int
    sha256: str
    http_status: int


def _now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def log_attempt(log_path: Path, **fields: Any) -> None:
    """Append one acquisition attempt to a CSV log."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    new = not log_path.exists()
    with log_path.open("a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=ATTEMPT_LOG_COLUMNS)
        if new:
            writer.writeheader()
        row = {k: fields.get(k, "") for k in ATTEMPT_LOG_COLUMNS}
        row["timestamp_utc"] = row["timestamp_utc"] or _now()
        writer.writerow(row)


def _md5sum(path: Path) -> str:
    import hashlib

    digest = hashlib.md5()  # noqa: S324 - integrity check against a published checksum
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def make_session(user_agent: str) -> requests.Session:
    session = requests.Session()
    session.headers["User-Agent"] = user_agent
    return session


def probe_size(session: requests.Session, url: str, timeout: float) -> int | None:
    """Return Content-Length from a HEAD request, or None if the server does not say."""
    resp = session.head(url, allow_redirects=True, timeout=timeout)
    resp.raise_for_status()
    length = resp.headers.get("Content-Length")
    return int(length) if length and length.isdigit() else None


def download_file(
    session: requests.Session,
    url: str,
    dest: Path,
    *,
    timeout: float = 120,
    max_retries: int = 4,
    backoff_seconds: float = 2.0,
    large_file_threshold_bytes: int | None = None,
    allow_large: bool = False,
    expected_md5: str | None = None,
) -> DownloadResult:
    """Download ``url`` to ``dest`` with retries and completeness checks.

    Retries use exponential backoff (``backoff_seconds * 2**attempt``) on connection
    errors, timeouts and 5xx responses. 4xx responses (including proxy 403) fail at once.
    """
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    last_error: Exception | None = None

    for attempt in range(max_retries + 1):
        try:
            with session.get(url, stream=True, timeout=timeout, allow_redirects=True) as resp:
                if 400 <= resp.status_code < 500:
                    raise AcquisitionError(f"HTTP {resp.status_code} for {url} (not retried)")
                resp.raise_for_status()
                expected = resp.headers.get("Content-Length")
                expected_n = int(expected) if expected and expected.isdigit() else None
                if (
                    large_file_threshold_bytes is not None
                    and expected_n is not None
                    and expected_n > large_file_threshold_bytes
                    and not allow_large
                ):
                    raise ApprovalRequired(
                        f"{url} is {expected_n / 1e6:.1f} MB, above the approval threshold "
                        f"({large_file_threshold_bytes / 1e6:.0f} MB). Re-run with --allow-large."
                    )
                written = 0
                with part.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1 << 20):
                        if chunk:
                            fh.write(chunk)
                            written += len(chunk)
                # Content-Length counts bytes on the wire. With Content-Encoding (e.g.
                # gzip) requests decompresses the body, so compare raw bytes instead.
                encoded = resp.headers.get("Content-Encoding", "identity") != "identity"
                received = written
                if encoded:
                    raw_tell = getattr(getattr(resp, "raw", None), "tell", None)
                    received = raw_tell() if callable(raw_tell) else None
                if expected_n is not None and received is not None and received != expected_n:
                    raise AcquisitionError(
                        f"Incomplete download for {url}: got {received} of {expected_n} bytes"
                    )
                if written == 0:
                    raise AcquisitionError(f"Empty response body for {url}")
                if expected_md5:
                    actual_md5 = _md5sum(part)
                    if actual_md5 != expected_md5.lower():
                        raise AcquisitionError(
                            f"MD5 mismatch for {url}: expected {expected_md5}, got {actual_md5}"
                        )
                part.replace(dest)
                return DownloadResult(dest, written, sha256sum(dest), resp.status_code)
        except ApprovalRequired as exc:
            part.unlink(missing_ok=True)
            raise exc
        except AcquisitionError as exc:
            part.unlink(missing_ok=True)
            if "not retried" in str(exc):
                raise
            last_error = exc
        except (requests.ConnectionError, requests.Timeout, requests.HTTPError) as exc:
            part.unlink(missing_ok=True)
            if isinstance(exc, requests.exceptions.ProxyError) and "403" in str(exc):
                raise AcquisitionError(
                    f"Host blocked by the network proxy (HTTP 403 on CONNECT) for {url}; "
                    "not retried. Allow the host in the environment's network settings."
                ) from exc
            last_error = exc
        if attempt < max_retries:
            wait = backoff_seconds * (2**attempt)
            logger.warning("Attempt %d for %s failed (%s); retrying in %.0fs",
                           attempt + 1, url, last_error, wait)
            time.sleep(wait)

    raise AcquisitionError(f"Failed to download {url} after {max_retries + 1} attempts: "
                           f"{last_error}")


def resolve_depmap_files(
    session: requests.Session, listing_url: str, release: str, patterns: dict[str, str],
    timeout: float = 120,
) -> dict[str, str]:
    """Resolve DepMap file keys to download URLs from the portal's file listing.

    The listing is a CSV with (at least) ``release``, ``filename`` and ``url`` columns.
    Exactly one file must match each pattern within the pinned release.
    """
    if release in ("", "PIN_AT_PHASE_2"):
        raise AcquisitionError(
            "DepMap release is not pinned in config/datasets.yaml. Inspect the listing "
            f"({listing_url}) and set datasets.depmap.release to one exact release name."
        )
    resp = session.get(listing_url, timeout=timeout)
    resp.raise_for_status()
    rows = list(csv.DictReader(io.StringIO(resp.text)))
    in_release = [r for r in rows if r.get("release") == release]
    if not in_release:
        raise AcquisitionError(f"DepMap release '{release}' not found in listing")
    resolved: dict[str, str] = {}
    for key, pattern in patterns.items():
        hits = [r for r in in_release if re.search(pattern, r.get("filename", ""))]
        if len(hits) != 1:
            names = [h.get("filename") for h in hits]
            raise AcquisitionError(f"DepMap pattern for {key} matched {len(hits)} files: {names}")
        resolved[key] = hits[0]["url"]
    return resolved


def acquire_all(
    cfg: ProjectConfig,
    datasets: list[str] | None = None,
    allow_large: bool = False,
    session: requests.Session | None = None,
) -> list[dict[str, Any]]:
    """Download every configured file (or those of ``datasets``) and update the manifest.

    Returns one status record per file. Failures are logged and returned; they are not
    raised, so a single blocked host does not hide the status of the others.
    """
    acq = cfg.project["acquisition"]
    session = session or make_session(acq["user_agent"])
    raw_dir = cfg.path("raw")
    manifest_path = cfg.path("manifest")
    attempt_log = cfg.path("reports") / "acquisition_attempts.csv"
    threshold = int(acq["large_file_threshold_mb"]) * 1024 * 1024
    results: list[dict[str, Any]] = []

    for ds_name, ds in cfg.datasets["datasets"].items():
        if datasets and ds_name not in datasets:
            continue
        if ds.get("optional") and not datasets:
            # Optional sources are not needed by any stage; fetch them only on request
            # (--dataset NAME), so their failure cannot block the default workflow.
            logger.info("Skipping optional dataset %s (request it with --dataset)", ds_name)
            continue
        files = dict(ds.get("files", {}))
        urls: dict[str, str] = {k: v["url"] for k, v in files.items() if "url" in v}
        pattern_keys = {k: v["filename_pattern"] for k, v in files.items()
                        if "filename_pattern" in v}
        if pattern_keys:
            try:
                urls.update(resolve_depmap_files(session, ds["listing_url"], ds["release"],
                                                 pattern_keys, acq["timeout_seconds"]))
            except Exception as exc:  # noqa: BLE001 - recorded and reported
                for key in pattern_keys:
                    rec = dict(dataset=ds_name, file_key=key, url=ds.get("listing_url", ""),
                               status="failed", detail=f"listing: {exc}")
                    log_attempt(attempt_log, **rec)
                    results.append(rec)
                    logger.error("%s/%s: %s", ds_name, key, exc)

        for key, url in urls.items():
            dest = raw_dir / files[key]["dest"]
            rec: dict[str, Any] = dict(dataset=ds_name, file_key=key, url=url)
            try:
                res = download_file(
                    session, url, dest,
                    timeout=acq["timeout_seconds"], max_retries=acq["max_retries"],
                    backoff_seconds=acq["backoff_seconds"],
                    large_file_threshold_bytes=threshold, allow_large=allow_large,
                    expected_md5=files[key].get("expected_md5"),
                )
                upsert_entry(manifest_path, ManifestEntry(
                    dataset=ds_name, file_key=key, source_url=url, release=str(ds["release"]),
                    local_path=str(dest.relative_to(cfg.root)), download_utc=_now(),
                    size_bytes=res.size_bytes, sha256=res.sha256, license=ds.get("license", ""),
                ))
                rec.update(status="ok", http_status=res.http_status, size_bytes=res.size_bytes)
                logger.info("Downloaded %s/%s (%d bytes)", ds_name, key, res.size_bytes)
            except ApprovalRequired as exc:
                rec.update(status="needs_approval", detail=str(exc))
                logger.warning("%s", exc)
            except Exception as exc:  # noqa: BLE001 - recorded and reported
                rec.update(status="failed", detail=str(exc))
                logger.error("%s/%s failed: %s", ds_name, key, exc)
            log_attempt(attempt_log, **rec)
            results.append(rec)
    return results
