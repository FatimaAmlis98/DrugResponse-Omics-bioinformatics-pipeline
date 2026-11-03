"""Download manager: verified public URLs, resume, size and checksum checks, provenance.

Design rules (master prompt Part 5.2):
- never silently substitute a different file: the URL is recorded exactly as requested;
- a file is considered complete only when its size matches the server's Content-Length
  (when given) and, if an expected checksum is supplied, the checksum matches;
- partial downloads are kept as ``<name>.part`` and resumed with an HTTP Range request;
- a complete file already on disk is not downloaded again.
"""

from __future__ import annotations

import hashlib
import logging
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

from ..provenance import ProvenanceRecord, append_record, sha256_file

log = logging.getLogger(__name__)
USER_AGENT = "drug-memory-atlas/0.1 (research data download)"


class DownloadError(RuntimeError):
    pass


@dataclass
class DownloadResult:
    path: Path
    url: str
    size: int
    sha256: str
    downloaded: bool  # False if an existing verified file was reused


def _normalise_url(url: str) -> str:
    # GEO lists files as ftp://ftp.ncbi.nlm.nih.gov/...; the same paths are served over HTTPS.
    if url.startswith("ftp://ftp.ncbi.nlm.nih.gov/"):
        return "https://" + url.removeprefix("ftp://")
    return url


def _remote_size(url: str, timeout: int) -> int | None:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            length = resp.headers.get("Content-Length")
            return int(length) if length is not None else None
    except urllib.error.HTTPError as e:
        if e.code in (403, 405):  # some servers refuse HEAD; size will be checked after GET
            return None
        raise DownloadError(f"HEAD {url} failed: HTTP {e.code}") from e


def _verify(path: Path, expected_size: int | None, expected_sha256: str | None, expected_md5: str | None) -> str:
    size = path.stat().st_size
    if expected_size is not None and size != expected_size:
        raise DownloadError(f"{path.name}: size {size} != expected {expected_size} (incomplete download?)")
    digest = sha256_file(path)
    if expected_sha256 and digest != expected_sha256:
        raise DownloadError(f"{path.name}: SHA-256 mismatch")
    if expected_md5:
        md5 = hashlib.md5(path.read_bytes()).hexdigest()
        if md5 != expected_md5:
            raise DownloadError(f"{path.name}: MD5 mismatch")
    return digest


def download(
    url: str,
    dest_dir: Path,
    filename: str | None = None,
    expected_sha256: str | None = None,
    expected_md5: str | None = None,
    ledger: Path | None = None,
    source_id: str | None = None,
    retries: int = 4,
    timeout: int = 120,
) -> DownloadResult:
    """Download ``url`` into ``dest_dir`` with resume and integrity checks.

    Raises DownloadError when the file cannot be fetched or fails verification; it never
    returns an unverified file.
    """
    url = _normalise_url(url)
    dest_dir.mkdir(parents=True, exist_ok=True)
    name = filename or url.rstrip("/").split("/")[-1].split("?")[0]
    final = dest_dir / name
    part = dest_dir / (name + ".part")
    expected_size = _remote_size(url, timeout)

    if final.exists():
        try:
            digest = _verify(final, expected_size, expected_sha256, expected_md5)
            log.info("reusing verified %s", final)
            return DownloadResult(final, url, final.stat().st_size, digest, downloaded=False)
        except DownloadError as e:
            log.warning("existing file failed verification, re-downloading: %s", e)
            final.unlink()

    for attempt in range(retries):
        offset = part.stat().st_size if part.exists() else 0
        headers = {"User-Agent": USER_AGENT}
        if offset:
            headers["Range"] = f"bytes={offset}-"
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                if offset and resp.status != 206:  # server ignored Range: start over
                    offset = 0
                mode = "ab" if offset else "wb"
                with open(part, mode) as f:
                    while chunk := resp.read(1 << 20):
                        f.write(chunk)
            break
        except urllib.error.HTTPError as e:
            if e.code == 416 and expected_size is not None and offset == expected_size:
                break  # already complete
            if e.code in (404, 410):
                raise DownloadError(f"GET {url} failed: HTTP {e.code} (not found)") from e
            err: Exception = e
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            err = e
        if attempt == retries - 1:
            raise DownloadError(f"GET {url} failed after {retries} attempts: {err}")
        wait = 2 ** (attempt + 1)
        log.warning("download error (%s); retrying in %ss", err, wait)
        time.sleep(wait)

    digest = _verify(part, expected_size, expected_sha256, expected_md5)
    part.rename(final)
    if ledger is not None:
        append_record(
            ProvenanceRecord(
                output=str(final),
                inputs=[url],
                step="download",
                source_ids=[source_id] if source_id else [],
                output_sha256=digest,
                parameters={"size": final.stat().st_size},
            ),
            ledger,
        )
    return DownloadResult(final, url, final.stat().st_size, digest, downloaded=True)
