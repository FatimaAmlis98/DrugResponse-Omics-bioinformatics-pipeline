from dataclasses import replace

from drug_memory_atlas.analysis.evidence import StudyEvidence, overall_level, study_level

BASE = StudyEvidence(
    study_id="s1",
    independence_group="g1",
    metadata_ok=True,
    treatment_significant=True,
    withdrawal_documented=True,
    persists_after_withdrawal=True,
    min_bio_replicates=3,
    fdr_controlled=True,
    has_reference=True,
)


def test_study_levels():
    assert study_level(replace(BASE, metadata_ok=False)) == 0
    assert study_level(replace(BASE, treatment_significant=False)) == 0
    assert study_level(replace(BASE, withdrawal_documented=False)) == 1
    assert study_level(replace(BASE, persists_after_withdrawal=False)) == 1
    assert study_level(replace(BASE, min_bio_replicates=1)) == 2  # no replicates: cannot reach E3
    assert study_level(BASE) == 3


def test_non_independent_studies_do_not_reach_e4():
    a = BASE
    b = replace(BASE, study_id="s2")  # same independence group
    level, why = overall_level([a, b])
    assert level == 3
    assert "not independent" in why


def test_e4_needs_independent_group_and_one_e3():
    a = BASE
    b = replace(BASE, study_id="s2", independence_group="g2", min_bio_replicates=1)  # E2
    assert overall_level([a, b])[0] == 4
    a2 = replace(a, min_bio_replicates=1)  # both E2
    assert overall_level([a2, b])[0] == 2


def test_e5_with_lineage_support():
    b = replace(BASE, study_id="s2", independence_group="g2", lineage_support=True)
    assert overall_level([BASE, b])[0] == 5


def test_deterministic_and_empty():
    ev = [BASE, replace(BASE, study_id="s2", independence_group="g2")]
    assert overall_level(ev) == overall_level(list(reversed(ev)))
    assert overall_level([]) == (0, "no studies")


def test_e4_requires_same_direction():
    up = replace(BASE, direction=1)
    down = replace(BASE, study_id="s2", independence_group="g2", direction=-1)
    level, why = overall_level([up, down])
    assert level == 3 and "OPPOSITE" in why
    assert overall_level([up, replace(down, direction=1)])[0] == 4
