import hashlib
import threading
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

import pytest

from drug_memory_atlas.data.download import DownloadError, download
from drug_memory_atlas.provenance import ProvenanceRecord, append_record, read_ledger, sha256_file


class RangeHandler(SimpleHTTPRequestHandler):
    """Static file server with single-range support, for testing resume."""

    def log_message(self, *a):
        pass

    def send_head(self):
        rng = self.headers.get("Range")
        path = self.translate_path(self.path)
        try:
            data = open(path, "rb").read()
        except OSError:
            self.send_error(404)
            return None
        if rng:
            start = int(rng.split("=")[1].split("-")[0])
            if start >= len(data):
                self.send_error(416)
                return None
            body = data[start:]
            self.send_response(206)
        else:
            body = data
            self.send_response(200)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        import io

        if rng and self.command == "HEAD":
            return io.BytesIO(b"")
        return io.BytesIO(body)


@pytest.fixture
def server(tmp_path):
    root = tmp_path / "srv"
    root.mkdir()
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), partial(RangeHandler, directory=str(root)))
    t = threading.Thread(target=httpd.serve_forever, daemon=True)
    t.start()
    yield root, f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()


def test_download_verifies_and_records(server, tmp_path):
    root, base = server
    payload = b"x" * 5000
    (root / "f.txt").write_bytes(payload)
    ledger = tmp_path / "ledger.jsonl"
    res = download(
        f"{base}/f.txt",
        tmp_path / "out",
        expected_sha256=hashlib.sha256(payload).hexdigest(),
        ledger=ledger,
        source_id="TEST1",
    )
    assert res.downloaded and res.path.read_bytes() == payload
    rec = read_ledger(ledger)[0]
    assert rec["source_ids"] == ["TEST1"] and rec["output_sha256"] == res.sha256
    again = download(f"{base}/f.txt", tmp_path / "out")
    assert not again.downloaded  # verified existing file reused


def test_resume_from_partial(server, tmp_path):
    root, base = server
    payload = bytes(range(256)) * 40
    (root / "g.bin").write_bytes(payload)
    out = tmp_path / "out"
    out.mkdir()
    (out / "g.bin.part").write_bytes(payload[:1000])
    res = download(f"{base}/g.bin", out)
    assert res.path.read_bytes() == payload


def test_checksum_mismatch_raises_and_does_not_publish(server, tmp_path):
    root, base = server
    (root / "h.txt").write_bytes(b"abc")
    with pytest.raises(DownloadError, match="SHA-256"):
        download(f"{base}/h.txt", tmp_path / "out", expected_sha256="0" * 64)
    assert not (tmp_path / "out" / "h.txt").exists()


def test_corrupt_existing_file_is_replaced(server, tmp_path):
    root, base = server
    (root / "k.txt").write_bytes(b"good data")
    out = tmp_path / "out"
    out.mkdir()
    (out / "k.txt").write_bytes(b"bad")  # wrong size vs server
    res = download(f"{base}/k.txt", out)
    assert res.downloaded and res.path.read_bytes() == b"good data"


def test_missing_remote_file(server, tmp_path):
    _, base = server
    with pytest.raises(DownloadError):
        download(f"{base}/nope.txt", tmp_path / "out", retries=1)


def test_provenance_record_requires_existing_output(tmp_path):
    with pytest.raises(FileNotFoundError):
        ProvenanceRecord.for_file(tmp_path / "missing.csv", inputs=[], step="x")
    f = tmp_path / "o.csv"
    f.write_text("a\n")
    rec = ProvenanceRecord.for_file(f, inputs=["in"], step="s", parameters={"k": 1})
    assert rec.output_sha256 == sha256_file(f)
    append_record(rec, tmp_path / "l.jsonl")
    assert read_ledger(tmp_path / "l.jsonl")[0]["parameters"] == {"k": 1}
