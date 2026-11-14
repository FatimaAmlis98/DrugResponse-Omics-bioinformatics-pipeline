"""Download every raw input into data/raw and write data/raw/MANIFEST.tsv
(relative path, source URL, download timestamp UTC, bytes, sha256).

Run:  uv run python scripts/download_data.py            # skip files already present
      uv run python scripts/download_data.py --force    # re-download everything
If any download fails the script exits non-zero and names the file, URL and error.
Nothing is ever simulated or substituted."""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import subprocess
import sys
import urllib.parse
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"

PLOS = "https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1002353."
BOONE = "https://boonelab.ccbr.utoronto.ca/supplement/costanzo2016/data_files/"
SGD = "https://downloads.yeastgenome.org/curation/"

SOURCES: list[tuple[str, str]] = [
    ("berry_gasch_2011/pgen.1002353.s005_TableS1.xls", PLOS + "s005"),
    ("berry_gasch_2011/pgen.1002353.s006_TableS2.xls", PLOS + "s006"),
    ("berry_gasch_2011/pgen.1002353.s009_TableS5.xls", PLOS + "s009"),
    ("berry_gasch_2011/article.html",
     "https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1002353"),
    ("berry_gasch_2011/fig2.png",
     "https://journals.plos.org/plosgenetics/article/figure/image?size=large&id=10.1371/journal.pgen.1002353.g002"),
    ("costanzo2016/Data_File_S1_Raw_genetic_interaction_datasets_Pair-wise_interaction_format.zip",
     BOONE + urllib.parse.quote("Data File S1_Raw genetic interaction datasets: Pair-wise interaction format.zip")),
    ("costanzo2016/Data_File_S3_Genetic_interaction_profile_similarity_matrices.zip",
     BOONE + urllib.parse.quote("Data File S3_Genetic interaction profile similarity matrices.zip")),
    ("costanzo2016/Data_File_S7_Pleiotropic_gene_analysis.xlsx",
     BOONE + urllib.parse.quote("Data File S7_Pleiotropic gene analysis.xlsx")),
    ("sgd/SGD_features.tab", SGD + "chromosomal_feature/SGD_features.tab"),
    ("sgd/SGD_features.README", SGD + "chromosomal_feature/SGD_features.README"),
    ("sgd/phenotype_data.tab", SGD + "literature/phenotype_data.tab"),
    ("sgd/gene_association.sgd.gaf.gz", SGD + "literature/gene_association.sgd.gaf.gz"),
    ("sgd/go_slim_mapping.tab", SGD + "literature/go_slim_mapping.tab"),
    ("sgd/go_protein_complex_slim.tab", SGD + "literature/go_protein_complex_slim.tab"),
    ("sgd/protein_properties.tab", SGD + "calculated_protein_info/protein_properties.tab"),
    ("sgd/go-basic.obo", "https://purl.obolibrary.org/obo/go/go-basic.obo"),
    ("paxdb/4932-WHOLE_ORGANISM-integrated.txt",
     "https://pax-db.org/downloads/5.0/datasets/4932/4932-WHOLE_ORGANISM-integrated.txt"),
]

ZIPS = ["costanzo2016/Data_File_S1_Raw_genetic_interaction_datasets_Pair-wise_interaction_format.zip",
        "costanzo2016/Data_File_S3_Genetic_interaction_profile_similarity_matrices.zip"]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    r = subprocess.run(["curl", "-sS", "-L", "--fail", "--retry", "3", "--max-time", "1800",
                        "-o", str(tmp), url], capture_output=True, text=True)
    if r.returncode != 0:
        tmp.unlink(missing_ok=True)
        sys.exit(f"DOWNLOAD FAILED\n  file: {dest.relative_to(ROOT)}\n  url:  {url}\n  error: {r.stderr.strip()}")
    tmp.rename(dest)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    manifest = RAW / "MANIFEST.tsv"
    previous = {}
    if manifest.exists():
        for line in manifest.read_text().splitlines()[1:]:
            f = line.split("\t")
            previous[f[0]] = f
    rows = []
    for rel, url in SOURCES:
        dest = RAW / rel
        if args.force or not dest.exists():
            print(f"downloading {rel}")
            fetch(url, dest)
            when = dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
        else:
            when = previous.get(rel, [None, None, None])[2] or dt.datetime.fromtimestamp(
                dest.stat().st_mtime, dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
        rows.append([rel, url, when, str(dest.stat().st_size), sha256(dest)])
    for z in ZIPS:
        out = RAW / "costanzo2016" / "extracted"
        out.mkdir(exist_ok=True)
        with zipfile.ZipFile(RAW / z) as zf:
            for info in zf.infolist():
                name = Path(info.filename).name
                if not name or info.is_dir():
                    continue
                target = out / name
                if not target.exists() or target.stat().st_size != info.file_size:
                    with zf.open(info) as src, target.open("wb") as dst:
                        while chunk := src.read(1 << 20):
                            dst.write(chunk)
                rows.append([f"costanzo2016/extracted/{name}", f"extracted from {Path(z).name}",
                             "-", str(target.stat().st_size), sha256(target)])
    manifest.write_text("path\tsource_url\tdownloaded_utc\tbytes\tsha256\n"
                        + "\n".join("\t".join(r) for r in rows) + "\n")
    print(f"wrote {manifest}")


if __name__ == "__main__":
    main()
