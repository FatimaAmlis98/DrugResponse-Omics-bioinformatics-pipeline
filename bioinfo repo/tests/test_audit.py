"""End-to-end audit test on a SYNTHETIC project with known ground truth (see conftest)."""

import math

import pytest

from drugresponse_omics.audit import min_detectable_correlation, run_audit
from drugresponse_omics.cli import main


def test_min_detectable_correlation():
    assert math.isnan(min_detectable_correlation(3))
    r20, r100 = min_detectable_correlation(20), min_detectable_correlation(100)
    assert 0 < r100 < r20 < 1
    assert r20 == pytest.approx(0.59, abs=0.01)  # Fisher-z, alpha .05, power .8


def test_run_audit_counts(synthetic_project):
    out = run_audit(synthetic_project, write=True)
    cov = out.drug_coverage.set_index(["dataset", "drug"])

    pac = cov.loc[("GDSC2", "paclitaxel")]
    assert pac["n_breast_cell_lines"] == 29          # 30 breast minus SYN05 (missing LN_IC50)
    assert pac["n_breast_with_expression"] == 27     # SYN29, SYN30 lack expression
    assert bool(pac["meets_target"]) is True

    dox = cov.loc[("GDSC2", "doxorubicin")]
    assert dox["n_breast_with_expression"] == 12
    assert bool(dox["meets_target"]) is False

    ctrp_pac = cov.loc[("CTRPv2", "paclitaxel")]
    assert ctrp_pac["n_breast_with_expression"] == 20   # SYN99 unmapped to DepMap
    assert cov.loc[("CTRPv2", "doxorubicin")]["n_records"] == 0

    ov = out.cell_line_overlap.set_index("drug").loc["paclitaxel"]
    assert ov["n_shared"] == 19 and ov["n_ctrp_only"] == 1   # SYN05 missing in GDSC

    mapping = out.cell_line_mapping
    assert (mapping["match_method"] == "unmatched").sum() == 1   # SYN99 kept, not dropped

    clin = out.clinical_summary.set_index("accession")
    assert clin.loc["GSE25065", "n_samples"] == 3
    assert "pathologic_response_pcr_rd" in clin.loc["GSE25065", "response_fields"]

    tables = synthetic_project.path("tables")
    for name in ("dataset_summary", "drug_coverage", "cell_line_overlap",
                 "cell_line_mapping", "drug_mapping", "clinical_cohort_summary"):
        assert (tables / f"{name}.csv").exists()


def test_cli_audit_refuses_without_manifest(tmp_path, synthetic_project):
    synthetic_project.path("manifest").unlink()
    code = main(["--config", str(synthetic_project.root / "config" / "project.yaml"), "audit"])
    assert code == 3
