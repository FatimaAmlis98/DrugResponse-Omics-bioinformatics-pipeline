"""The Snakemake workflow builds a complete DAG on a fresh project (no data, dry run)."""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(shutil.which("snakemake") is None and
                    subprocess.run([sys.executable, "-c", "import snakemake"]).returncode != 0,
                    reason="snakemake not installed")
def test_snakemake_dry_run_plans_all_stages(tmp_path):
    shutil.copytree(ROOT / "config", tmp_path / "config")
    shutil.copytree(ROOT / "workflows", tmp_path / "workflows")
    res = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", "workflows/Snakefile", "--configfile",
         "config/project.yaml", "-n", "--cores", "1"],
        cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    out = res.stdout + res.stderr
    for rule in ("acquire", "audit", "preprocess", "discover", "pathways", "validate",
                 "robustness", "clinical", "report"):
        assert f"rule {rule}" in out
