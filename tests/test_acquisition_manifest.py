"""Tests for downloads and the provenance manifest (no network; mocked sessions)."""

from __future__ import annotations

import hashlib

import pytest
import requests

from drugresponse_omics.acquisition import (
    AcquisitionError,
    ApprovalRequired,
    acquire_all,
    download_file,
    log_attempt,
)
from drugresponse_omics.data_manifest import (
    ManifestEntry,
    read_manifest,
    require_in_manifest,
    sha256sum,
    upsert_entry,
)


class FakeResponse:
    def __init__(self, body: bytes, status: int = 200, content_length: int | None = None):
        self.body, self.status_code = body, status
        n = len(body) if content_length is None else content_length
        self.headers = {"Content-Length": str(n)}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}")

    def iter_content(self, chunk_size):
        yield self.body


class FakeSession:
    def __init__(self, responses):
        self.responses = list(responses)
        self.calls = 0

    def get(self, *a, **k):
        self.calls += 1
        r = self.responses.pop(0)
        if isinstance(r, Exception):
            raise r
        return r


def test_download_success_and_checksum(tmp_path):
    body = b"SYNTHETIC payload"
    res = download_file(FakeSession([FakeResponse(body)]), "http://x", tmp_path / "f.bin",
                        backoff_seconds=0)
    assert res.size_bytes == len(body)
    assert res.sha256 == hashlib.sha256(body).hexdigest()
    assert not (tmp_path / "f.bin.part").exists()


def test_download_retries_then_succeeds(tmp_path):
    s = FakeSession([requests.ConnectionError("boom"), FakeResponse(b"ok")])
    download_file(s, "http://x", tmp_path / "f", backoff_seconds=0, max_retries=2)
    assert s.calls == 2


def test_incomplete_download_raises_and_cleans_up(tmp_path):
    s = FakeSession([FakeResponse(b"abc", content_length=10)] * 2)
    with pytest.raises(AcquisitionError, match="Incomplete"):
        download_file(s, "http://x", tmp_path / "f", backoff_seconds=0, max_retries=1)
    assert not (tmp_path / "f").exists()
    assert not (tmp_path / "f.part").exists()


def test_client_error_not_retried(tmp_path):
    s = FakeSession([FakeResponse(b"", status=403), FakeResponse(b"x")])
    with pytest.raises(AcquisitionError, match="403"):
        download_file(s, "http://x", tmp_path / "f", backoff_seconds=0, max_retries=3)
    assert s.calls == 1


def test_large_file_requires_approval(tmp_path):
    s = FakeSession([FakeResponse(b"x" * 100)])
    with pytest.raises(ApprovalRequired):
        download_file(s, "http://x", tmp_path / "f", large_file_threshold_bytes=10)
    s = FakeSession([FakeResponse(b"x" * 100)])
    download_file(s, "http://x", tmp_path / "f", large_file_threshold_bytes=10,
                  allow_large=True)


def test_manifest_roundtrip_and_checksum_guard(tmp_path):
    f = tmp_path / "data" / "a.txt"
    f.parent.mkdir()
    f.write_text("SYNTHETIC")
    m = tmp_path / "manifest.csv"
    entry = ManifestEntry("ds", "k", "http://x", "r1", "data/a.txt", "t", f.stat().st_size,
                          sha256sum(f), "lic")
    upsert_entry(m, entry)
    upsert_entry(m, entry)  # idempotent
    assert len(read_manifest(m)) == 1
    assert require_in_manifest(m, "ds", "k", tmp_path) == f
    with pytest.raises(FileNotFoundError, match="not in the data manifest"):
        require_in_manifest(m, "ds", "missing", tmp_path)
    f.write_text("CHANGED")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        require_in_manifest(m, "ds", "k", tmp_path)


def test_attempt_log_appends(tmp_path):
    log = tmp_path / "log.csv"
    log_attempt(log, dataset="a", status="failed")
    log_attempt(log, dataset="b", status="ok")
    assert len(log.read_text().strip().splitlines()) == 3


def test_proxy_403_not_retried(tmp_path):
    err = requests.exceptions.ProxyError("Tunnel connection failed: 403 Forbidden")
    s = FakeSession([err, FakeResponse(b"x")])
    with pytest.raises(AcquisitionError, match="blocked by the network proxy"):
        download_file(s, "http://x", tmp_path / "f", backoff_seconds=0, max_retries=3)
    assert s.calls == 1


def test_md5_verified(tmp_path):
    body = b"SYNTHETIC"
    good = hashlib.md5(body).hexdigest()
    download_file(FakeSession([FakeResponse(body)]), "http://x", tmp_path / "a",
                  expected_md5=good)
    with pytest.raises(AcquisitionError, match="MD5 mismatch"):
        download_file(FakeSession([FakeResponse(body)]), "http://x", tmp_path / "b",
                      expected_md5="0" * 32, max_retries=0)
    assert not (tmp_path / "b").exists()


class _Raw:
    def __init__(self, n):
        self.n = n

    def tell(self):
        return self.n


def test_content_encoding_compares_wire_bytes(tmp_path):
    body = b"SYNTHETIC decompressed body, longer than the wire size"
    ok = FakeResponse(body, content_length=20)
    ok.headers["Content-Encoding"] = "gzip"
    ok.raw = _Raw(20)
    download_file(FakeSession([ok]), "http://x", tmp_path / "a")
    bad = FakeResponse(body, content_length=20)
    bad.headers["Content-Encoding"] = "gzip"
    bad.raw = _Raw(12)
    with pytest.raises(AcquisitionError, match="Incomplete"):
        download_file(FakeSession([bad]), "http://x", tmp_path / "b", max_retries=0)


def test_acquire_all_skips_optional_datasets_unless_requested(tmp_path, monkeypatch):
    """An optional source (e.g. DepMap, which blocks scripted access) must not run, or
    fail, in a default acquisition; it is fetched only when named explicitly."""
    from drugresponse_omics.config import ProjectConfig

    calls = []

    def fake_resolve(*args, **kwargs):
        calls.append("listing")
        raise RuntimeError("blocked")

    monkeypatch.setattr("drugresponse_omics.acquisition.resolve_depmap_files", fake_resolve)
    cfg = ProjectConfig(
        root=tmp_path,
        project={"paths": {"raw": "raw", "manifest": "manifest.csv", "reports": "reports"},
                 "acquisition": {"user_agent": "test", "large_file_threshold_mb": 1,
                                 "timeout_seconds": 1, "max_retries": 0,
                                 "backoff_seconds": 0}},
        drugs={},
        datasets={"datasets": {"depmap": {
            "optional": True, "release": "x", "listing_url": "https://example.invalid",
            "files": {"model": {"filename_pattern": "^Model\\.csv$", "dest": "d/Model.csv"}},
        }}},
    )
    assert acquire_all(cfg) == []
    assert calls == []
    requested = acquire_all(cfg, datasets=["depmap"])
    assert [r["status"] for r in requested] == ["failed"]
    assert calls == ["listing"]
