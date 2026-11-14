"""Compare every result table on disk with its committed version (git HEAD), by value.

Byte comparison is misleading for regenerated outputs: gzip stores a timestamp, and floating-point
rounding can differ in the last digits. This script compares tables cell by cell, with a numeric
tolerance, and reports per file: identical / numerically equivalent (within tolerance) / columns
added / values differ (with the largest difference) / missing.

Usage:
    python scripts/compare_to_committed.py [--tol 1e-9] [--out reports/reproducibility_check.md]
"""

from __future__ import annotations

import argparse
import io
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def committed_tables() -> list[str]:
    out = subprocess.check_output(["git", "ls-files", "reports/statistical_results"], cwd=ROOT, text=True)
    return [p for p in out.splitlines() if p.endswith((".csv", ".csv.gz"))]


def read_committed(rel: str) -> pd.DataFrame:
    blob = subprocess.check_output(["git", "show", f"HEAD:./{rel}"], cwd=ROOT)
    return pd.read_csv(io.BytesIO(blob), compression="gzip" if rel.endswith(".gz") else None)


def compare(rel: str, tol: float) -> dict:
    path = ROOT / rel
    if not path.exists():
        return {"file": rel, "status": "MISSING on disk", "max_abs_diff": np.nan}
    old, new = read_committed(rel), pd.read_csv(path)
    added = sorted(set(new.columns) - set(old.columns))
    removed = sorted(set(old.columns) - set(new.columns))
    if removed or len(old) != len(new):
        return {
            "file": rel,
            "status": f"SHAPE CHANGED (rows {len(old)}->{len(new)}, removed cols {removed})",
            "max_abs_diff": np.nan,
        }
    common = [c for c in old.columns if c in new.columns]
    o, n = old[common].reset_index(drop=True), new[common].reset_index(drop=True)

    def is_num(s: pd.Series) -> bool:  # booleans are compared exactly, like text
        return pd.api.types.is_numeric_dtype(s) and not pd.api.types.is_bool_dtype(s)

    num = [c for c in common if is_num(o[c]) and is_num(n[c])]
    other = [c for c in common if c not in num]
    text_equal = all(o[c].fillna("<NA>").astype(str).equals(n[c].fillna("<NA>").astype(str)) for c in other)
    diff = (o[num] - n[num]).abs()
    nan_mismatch = int((o[num].isna() != n[num].isna()).to_numpy().sum())
    max_diff = float(np.nanmax(diff.to_numpy())) if num and diff.notna().any().any() else 0.0
    if not text_equal or nan_mismatch:
        status = "VALUES DIFFER (text or missing values)"
    elif max_diff == 0:
        status = "identical"
    elif max_diff <= tol:
        status = "numerically equivalent"
    else:
        status = "VALUES DIFFER"
    if added:
        status += f"; columns added {added}"
    return {"file": rel, "status": status, "max_abs_diff": max_diff}


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tol", type=float, default=1e-9)
    p.add_argument("--out", type=Path)
    a = p.parse_args(argv)
    res = pd.DataFrame([compare(rel, a.tol) for rel in committed_tables()])
    bad = res.status.str.startswith(("VALUES DIFFER", "MISSING", "SHAPE"))
    text = res.to_markdown(index=False) if hasattr(res, "to_markdown") else res.to_string(index=False)
    print(text)
    print(f"\n{len(res)} tables; {int((~bad).sum())} reproduced; {int(bad.sum())} differ or missing")
    if a.out:
        a.out.write_text(text + "\n")
    return 1 if bad.any() else 0


if __name__ == "__main__":
    sys.exit(main())
