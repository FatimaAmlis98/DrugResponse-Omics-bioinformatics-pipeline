"""Pre-build checkpoint: summarise every raw file and reproduce the published Berry & Gasch
set sizes and overlaps. Writes data/raw/CHECKPOINT.md. Run with: uv run python scripts/checkpoint_report.py"""

from __future__ import annotations

import gzip
import io
import warnings
from pathlib import Path

import pandas as pd

from stressnet.ingest import ORF_RE, parse_acquired, parse_basal, parse_sgd_features

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
out: list[str] = ["# Checkpoint report: raw data\n"]


def count_lines(p: Path) -> int:
    op = gzip.open if p.suffix == ".gz" else open
    n = 0
    with op(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            n += chunk.count(b"\n")
    return n


def head_table(p: Path, comment=None, header="infer", n=3, sep="\t") -> pd.DataFrame:
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt", errors="replace") as fh:
        lines = [l for l in (fh.readline() for _ in range(200)) if l and not (comment and l.startswith(comment))]
    return pd.read_csv(io.StringIO("".join(lines[: n + 1])), sep=sep, header=0 if header == "infer" else None,
                       dtype=str, quoting=3)


man = pd.read_csv(RAW / "MANIFEST.tsv", sep="\t", dtype=str)
out.append("## Files (from MANIFEST.tsv)\n")
out.append("| path | bytes | sha256 | data rows | columns |\n|---|---:|---|---:|---:|")
summaries = {}
for _, r in man.iterrows():
    p = RAW / r.path
    rows = cols = ""
    if p.suffix in (".txt", ".tab", ".gz") and "README" not in p.name:
        comment = "!" if "gaf" in p.name else ("#" if "paxdb" in r.path else None)
        hdr = None if p.name in ("SGD_features.tab", "phenotype_data.tab", "go_slim_mapping.tab",
                                 "go_protein_complex_slim.tab") or "gaf" in p.name else "infer"
        h = head_table(p, comment=comment, header=hdr)
        n = count_lines(p)
        if "paxdb" in r.path:
            n = sum(1 for l in open(p) if not l.startswith("#"))
        elif "gaf" in p.name:
            n = sum(1 for l in gzip.open(p, "rt") if not l.startswith("!"))
        elif "Similarity" in p.name:
            n -= 2  # two header rows (allele names, ORFs)
        elif hdr == "infer":
            n -= 1
        rows, cols = n, h.shape[1]
        summaries[r.path] = h
    elif p.suffix in (".xls", ".xlsx"):
        xs = pd.read_excel(p, sheet_name=None, header=None, dtype=str)
        rows = "; ".join(f"{k}: {v.dropna(how='all').shape[0]}" for k, v in xs.items() if v.size)
        cols = "; ".join(f"{k}: {v.shape[1]}" for k, v in xs.items() if v.size)
        summaries[r.path] = {k: v for k, v in xs.items() if v.size}
    out.append(f"| {r.path} | {int(r.bytes):,} | `{r.sha256}` | {rows} | {cols} |")

out.append("\nRow counts for .xls/.xlsx are non-empty rows per sheet including header/legend rows.\n")
out.append("## Column names and first rows\n")
for k, h in summaries.items():
    out.append(f"### {k}\n")
    if isinstance(h, dict):
        for sh, df in h.items():
            df = df.dropna(how="all")
            out.append(f"Sheet `{sh}` ({df.shape[0]} non-empty rows x {df.shape[1]} cols), first 8 rows:\n")
            out.append("```\n" + df.head(8).map(lambda x: x[:60] if isinstance(x, str) else x).to_string() + "\n```\n")
    else:
        hh = h.iloc[:, :12].map(lambda x: x[:40] if isinstance(x, str) else x)
        more = f" (showing 12 of {h.shape[1]} columns)" if h.shape[1] > 12 else ""
        out.append(f"Columns{more}: {list(h.columns[:12])}\n")
        out.append("```\n" + hh.head(3).to_string() + "\n```\n")

# ---------- gene sets ----------
bg = RAW / "berry_gasch_2011"
basal = parse_basal(bg)
acq = parse_acquired(bg)
feat = parse_sgd_features(RAW / "sgd" / "SGD_features.tab")
std = {k: v for k, v in zip(feat.feature_name, feat.standard_name) if isinstance(v, str)}
out.append("## Gene counts per set (parsed)\n")
out.append(f"- basal (Table S1, 0.4 mM H2O2, no pretreatment): {basal.source_id.nunique()} unique ORFs "
           f"({len(basal)} rows; all match the ORF regex: {basal.source_id.str.match(ORF_RE).all()})")
S = {c: set(g.source_id) for c, g in acq.groupby("condition")}
for c, s in S.items():
    out.append(f"- acquired / {c}: {len(s)} unique ORFs")
u3 = S["NaCl"] | S["HS"] | S["DTT"]
out.append(f"- acquired union (NaCl|HS|DTT): {len(u3)}; with Tunicamycin: {len(u3 | S['Tunicamycin'])}\n")

na_rows = []
x = pd.read_excel(bg / "pgen.1002353.s006_TableS2.xls", header=None, dtype=str)
for gc, xc, cond in [(0, 1, "NaCl"), (2, 3, "HS"), (4, 5, "DTT")]:
    sub = x.iloc[6:]
    m = sub[(sub[xc] == "x") & sub[gc].isna()]
    na_rows += [(cond, int(i) + 1) for i in m.index]
out.append(f"Rows in Table S2 marked 'x' but whose gene cell is an Excel `#N/A` error (identity not recoverable "
           f"from the file): {na_rows}\n")

out.append("## Reproduction of published numbers (Berry & Gasch 2011)\n")
n, h, d = S["NaCl"], S["HS"], S["DTT"]
nna = {c: sum(1 for cc, _ in na_rows if cc == c) for c in ("NaCl", "HS", "DTT")}
venn = {
    "NaCl only": (len(n - h - d), nna["NaCl"], 130), "HS only": (len(h - n - d), nna["HS"], 172),
    "DTT only": (len(d - n - h), nna["DTT"], 378), "NaCl&HS only": (len((n & h) - d), 0, 42),
    "NaCl&DTT only": (len((n & d) - h), 0, 25), "HS&DTT only": (len((h & d) - n), 0, 66),
    "all three": (len(n & h & d), 0, 28),
}
out.append("| Fig. 2A region | parsed | + #N/A rows | total | published | match |\n|---|---:|---:|---:|---:|---|")
for k, (p, a, pub) in venn.items():
    out.append(f"| {k} | {p} | {a} | {p + a} | {pub} | {'yes' if p + a == pub else 'NO'} |")
tot = [("NaCl", len(n) + nna["NaCl"], 225), ("HS", len(h) + nna["HS"], 308), ("DTT", len(d) + nna["DTT"], 497),
       ("union", len(u3) + len(na_rows), 841), ("basal (Table S1)", basal.source_id.nunique(), 202)]
out.append("\n| total | parsed (+#N/A) | published (text) | match |\n|---|---:|---:|---|")
for k, p, pub in tot:
    out.append(f"| {k} | {p} | {pub} | {'yes' if p == pub else 'NO'} |")
triple = sorted(std.get(g) or g for g in n & h & d)
out.append(f"\nThe 28 triple-overlap genes (SGD standard names): {', '.join(triple)}\n")

b = set(basal.source_id)
out.append("## Basal vs acquired overlap (computed; NOT reported as a number in Berry & Gasch 2011)\n")
out.append(f"- basal ∩ acquired(NaCl|HS|DTT) = {len(b & u3)} of {len(b)} basal / {len(u3)} acquired")
out.append(f"- basal ∩ acquired(incl. Tunicamycin) = {len(b & (u3 | S['Tunicamycin']))}")
for c, s in S.items():
    out.append(f"- basal ∩ {c} = {len(b & s)}")

(RAW / "CHECKPOINT.md").write_text("\n".join(out) + "\n")
print("\n".join(out))
