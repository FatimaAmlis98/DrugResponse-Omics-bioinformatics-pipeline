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
    assert pac["n_breast_with_expression"] == 27     # SYN29, SYN30 lack RNA-seq
    assert bool(pac["meets_target"]) is True

    epi = cov.loc[("GDSC2", "epirubicin")]
    assert epi["n_breast_with_expression"] == 12
    assert bool(epi["meets_target"]) is False

    ctrp_pac = cov.loc[("CTRPv2", "paclitaxel")]
    assert ctrp_pac["n_breast_with_expression"] == 20   # SYN21 too few doses, SYN99 unmapped
    assert ctrp_pac["n_breast_curves_below_min_doses"] == 1
    assert cov.loc[("CTRPv2", "epirubicin")]["n_breast_with_expression"] == 10
    assert "class proxy" in cov.loc[("CTRPv2", "epirubicin")]["relation"]
    assert ("GDSC2", "doxorubicin") not in cov.index   # excluded drug skipped

    ov = out.cell_line_overlap.set_index("drug").loc["paclitaxel"]
    assert ov["n_shared"] == 19 and ov["n_ctrp_only"] == 1   # SYN05 missing in GDSC

    m = out.cell_line_mapping.set_index(["source", "source_id"])
    assert m.loc[("CTRPv2", "SYN01"), "reference_id"] == "SIDM00001"   # not the -BL normal
    assert m.loc[("CTRPv2", "SYN99"), "match_method"] == "unmatched"   # kept, not dropped

    src = out.expression_sources.set_index("model_id")
    assert src.loc["SIDM00003", "chosen_source"] == "Broad"            # Broad priority

    clin = out.clinical_summary.set_index("accession")
    assert clin.loc["GSE25065", "n_samples"] == 3

    tables = synthetic_project.path("tables")
    for name in ("dataset_summary", "drug_coverage", "cell_line_overlap", "cell_line_mapping",
                 "drug_mapping", "clinical_cohort_summary", "expression_sources"):
        assert (tables / f"{name}.csv").exists()


def test_cli_audit_refuses_without_manifest(synthetic_project):
    synthetic_project.path("manifest").unlink()
    code = main(["--config", str(synthetic_project.root / "config" / "project.yaml"), "audit"])
    assert code == 3
