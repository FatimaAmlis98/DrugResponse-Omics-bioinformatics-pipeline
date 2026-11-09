"""Stream a large remote .tar.gz and extract only selected members, without storing the archive.

The archive is fetched with parallel HTTP Range requests into a bounded window of
temporary chunk files. Chunks are fed in order into a streaming gzip+tar reader and
deleted once consumed, so disk use stays at about (window x chunk size) plus the
extracted members. The MD5 of the full byte stream is computed on the way and compared
with the expected checksum at the end (only possible when the whole archive is read).

Example (Oliveira et al. 2025, Zenodo 11058999):
    python scripts/stream_extract_archive.py \
        --url https://zenodo.org/api/records/11058999/files/oliveira_processed_data.tar.gz/content \
        --size 37421235970 --md5 468324d83d4d21b1fdb85381af0de8b7 \
        --keep to_zenodo/barcode_tables/ --keep to_zenodo/seurat_objects/ \
        --out data/raw/oliveira2025

A JSON provenance record (members kept, sizes, SHA-256, archive MD5 check) is written
to <out>/extraction_provenance.json. Standard library only.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import queue
import sys
import tarfile
import tempfile
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path

USER_AGENT = "drug-memory-atlas-downloader/0.1"


def fetch_range(url: str, start: int, end: int, dest: Path, retries: int = 6) -> None:
    """Download bytes [start, end] to dest, retrying with exponential backoff."""
    expected = end - start + 1
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}", "User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=120) as resp:
                if resp.status != 206:
                    raise RuntimeError(f"expected HTTP 206, got {resp.status}")
                data = resp.read()
            if len(data) != expected:
                raise RuntimeError(f"short read {len(data)}/{expected}")
            dest.write_bytes(data)
            return
        except Exception as e:  # network errors are retried; the final failure is raised
            if attempt == retries - 1:
                raise RuntimeError(f"range {start}-{end} failed after {retries} attempts: {e}") from e
            time.sleep(2 ** (attempt + 1))


class OrderedChunkStream:
    """File-like object yielding the archive bytes in order from downloaded chunk files."""

    def __init__(self, url: str, size: int, chunk: int, workers: int, window: int, tmpdir: Path):
        self.url, self.size, self.chunk = url, size, chunk
        self.n_chunks = (size + chunk - 1) // chunk
        self.tmpdir = tmpdir
        self.md5 = hashlib.md5()
        self.bytes_read = 0
        self._buf = b""  # current chunk
        self._pos = 0  # read offset within the current chunk
        self._next = 0  # next chunk index to consume
        self._slots = threading.Semaphore(window)  # bounds chunks on disk
        self._ready: list[queue.Queue[Exception | None]] = [queue.Queue(1) for _ in range(self.n_chunks)]
        self._pool = ThreadPoolExecutor(max_workers=workers)
        self._producer = threading.Thread(target=self._schedule, daemon=True)
        self._producer.start()

    def _path(self, i: int) -> Path:
        return self.tmpdir / f"chunk_{i:06d}"

    def _schedule(self) -> None:
        for i in range(self.n_chunks):
            self._slots.acquire()
            self._pool.submit(self._download, i)

    def _download(self, i: int) -> None:
        start = i * self.chunk
        end = min(start + self.chunk, self.size) - 1
        try:
            fetch_range(self.url, start, end, self._path(i))
            self._ready[i].put(None)
        except Exception as e:
            self._ready[i].put(e)

    def _load_next(self) -> bool:
        if self._next >= self.n_chunks:
            return False
        err = self._ready[self._next].get()
        if err is not None:
            raise err
        p = self._path(self._next)
        data = p.read_bytes()
        p.unlink()
        self._slots.release()
        self.md5.update(data)
        self._buf, self._pos = data, 0
        self._next += 1
        return True

    def read(self, n: int = -1) -> bytes:
        """Return up to n bytes (fewer only at end of stream); avoids re-copying the chunk."""
        parts: list[bytes] = []
        want = n
        while want != 0:
            avail = len(self._buf) - self._pos
            if avail == 0:
                if not self._load_next():
                    break
                continue
            take = avail if want < 0 else min(avail, want)
            parts.append(self._buf[self._pos : self._pos + take])
            self._pos += take
            if want > 0:
                want -= take
        out = b"".join(parts)
        self.bytes_read += len(out)
        return out

    def drain(self) -> None:
        """Consume the remaining bytes so the MD5 covers the whole archive."""
        self._buf, self._pos = b"", 0
        while self._load_next():
            self._buf, self._pos = b"", 0

    def close(self) -> None:
        self._pool.shutdown(wait=False, cancel_futures=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--url", required=True)
    p.add_argument("--size", type=int, required=True, help="archive size in bytes")
    p.add_argument("--md5", help="expected MD5 of the whole archive")
    p.add_argument("--keep", action="append", required=True, help="member path prefix to extract (repeatable)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--chunk-mb", type=int, default=64)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--window", type=int, default=16, help="max chunks held on disk")
    args = p.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    tmpdir = Path(tempfile.mkdtemp(prefix="chunks_", dir=args.out))
    stream = OrderedChunkStream(args.url, args.size, args.chunk_mb << 20, args.workers, args.window, tmpdir)
    kept, skipped = [], 0
    t0 = time.time()
    last = t0
    try:
        with tarfile.open(fileobj=stream, mode="r|gz") as tar:
            for m in tar:
                now = time.time()
                if now - last > 60:
                    pct = 100 * stream.bytes_read / args.size
                    print(f"[{now - t0:6.0f}s] {pct:5.1f}% compressed read; at {m.name}", flush=True)
                    last = now
                if not any(m.name.startswith(k) for k in args.keep):
                    skipped += 1
                    continue
                if not (m.isfile() or m.isdir()):
                    continue
                # tarfile 'data' filter rejects absolute paths, '..' and links outside out/
                tar.extract(m, path=args.out, filter="data")
                if m.isfile():
                    dest = args.out / m.name
                    kept.append({"member": m.name, "size": m.size, "sha256": sha256_file(dest)})
                    print(f"  kept {m.name} ({m.size / 1e6:.1f} MB)", flush=True)
        stream.drain()
    finally:
        stream.close()
        for leftover in tmpdir.glob("chunk_*"):
            leftover.unlink()
        tmpdir.rmdir()

    md5 = stream.md5.hexdigest()
    md5_ok = (md5 == args.md5) if args.md5 else None
    record = {
        "source_url": args.url,
        "archive_size": args.size,
        "archive_md5_expected": args.md5,
        "archive_md5_observed": md5,
        "archive_md5_ok": md5_ok,
        "keep_prefixes": args.keep,
        "members_kept": kept,
        "members_skipped": skipped,
        "finished_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "elapsed_s": round(time.time() - t0),
    }
    (args.out / "extraction_provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"done: kept {len(kept)} files, skipped {skipped}; archive MD5 ok = {md5_ok}")
    if md5_ok is False:
        print("ERROR: archive MD5 mismatch; extracted files must not be trusted", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
