"""Deterministic evidence levels (E0-E5) for persistence claims.

This is a project-specific framework (master prompt Part 9), not an established standard.
It operationalises the three dimensions of Shi et al. 2026 (Front Pharmacol,
10.3389/fphar.2026.1966584): persistence after withdrawal, maintenance across divisions or
clones, and functional consequence on rechallenge. The same inputs always give the same level.

  E0  insufficient metadata or data quality
  E1  treatment-associated change (significant treatment effect)
  E2  signal still detectable after a documented drug-free interval
  E3  E2 with replicate-aware statistics (>= 2 biological replicates per group, FDR-controlled)
      and an appropriate untreated/vehicle reference
  E4  E3-or-E2 persistence reproduced in at least one independent study (different lab or model)
      IN THE SAME DIRECTION, AND at least one of the supporting studies reaches E3
  E5  E4 plus lineage-resolved or measured-rechallenge support

E5 does not establish epigenetic memory or causality.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class StudyEvidence:
    """Evidence for one gene/program in one study."""

    study_id: str
    independence_group: str  # studies sharing a lab/model share a group (e.g. "WM989_Shaffer")
    metadata_ok: bool
    treatment_significant: bool
    withdrawal_documented: bool
    persists_after_withdrawal: bool  # e.g. persistence call 'persistent' or 'partial' with padj < alpha
    min_bio_replicates: int
    fdr_controlled: bool
    has_reference: bool
    lineage_support: bool = False
    rechallenge_support: bool = False
    direction: int = 0  # sign of the treatment effect (+1 up, -1 down, 0 unknown); E4 needs agreement


def study_level(ev: StudyEvidence) -> int:
    """Evidence level (0-3) attainable within a single study."""
    if not ev.metadata_ok:
        return 0
    if not ev.treatment_significant:
        return 0
    if not (ev.withdrawal_documented and ev.persists_after_withdrawal):
        return 1
    if ev.min_bio_replicates >= 2 and ev.fdr_controlled and ev.has_reference:
        return 3
    return 2


def overall_level(evidence: list[StudyEvidence]) -> tuple[int, str]:
    """Combine studies into one level with a short, reproducible justification."""
    if not evidence:
        return 0, "no studies"
    levels = {ev.study_id: study_level(ev) for ev in evidence}
    best = max(levels.values())
    persisting = [ev for ev in evidence if levels[ev.study_id] >= 2]
    # Reproduction must agree in direction: evaluate each direction separately. Direction 0 (unknown)
    # is compatible with either.
    for sign in (1, -1):
        same = [ev for ev in persisting if ev.direction in (sign, 0)]
        groups = {ev.independence_group for ev in same}
        if len(groups) >= 2 and any(levels[ev.study_id] == 3 for ev in same):
            base = f"persistence in {len(groups)} independent groups (same direction), >=1 at E3"
            if any(ev.lineage_support or ev.rechallenge_support for ev in same):
                return 5, base + ", with lineage/rechallenge support"
            return 4, base
    detail = ", ".join(f"{k}=E{v}" for k, v in sorted(levels.items()))
    all_groups = {ev.independence_group for ev in persisting}
    if best >= 2 and len(all_groups) >= 2:
        detail += " (persistent in independent groups but in OPPOSITE directions)"
    elif best >= 2 and len(persisting) > 1:
        detail += " (supporting studies are not independent)"
    return best, detail
