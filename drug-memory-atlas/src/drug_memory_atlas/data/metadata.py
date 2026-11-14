"""Harmonized sample metadata schema and condition mapping.

Original metadata are always preserved alongside harmonized fields. A sample that matches no
condition, or more than one, is an error: mappings must be explicit (config/datasets.yaml).
"""

from __future__ import annotations

import re
from enum import StrEnum
from typing import Any

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, field_validator


class ConditionClass(StrEnum):
    baseline = "baseline"
    vehicle = "vehicle"
    on_treatment = "on_treatment"
    post_withdrawal = "post_withdrawal"
    continuous_endpoint = "continuous_endpoint"
    sequential = "sequential"


class SampleMetadata(BaseModel):
    """One harmonized sample. Unknown values are None, never guessed."""

    model_config = ConfigDict(extra="forbid")

    study_id: str
    sample_id: str
    condition: str
    condition_class: ConditionClass
    treatment: str | None = None
    treatment_duration_days: float | None = Field(default=None, ge=0)
    withdrawal_duration_days: float | None = Field(default=None, ge=0)
    batch: str | None = None
    biological_replicate: str | None = None
    technical_replicates: int | None = Field(default=None, ge=1)
    cancer_type: str | None = None
    model: str | None = None
    assay_type: str | None = None
    original_title: str | None = None

    @field_validator("withdrawal_duration_days")
    @classmethod
    def _withdrawal_needs_class(cls, v: float | None, info: Any) -> float | None:
        if v is not None and info.data.get("condition_class") not in (ConditionClass.post_withdrawal, None):
            raise ValueError("withdrawal_duration_days is only valid for post_withdrawal samples")
        return v


class MappingError(ValueError):
    pass


def map_conditions(samples: pd.DataFrame, study_id: str, study_cfg: dict[str, Any]) -> pd.DataFrame:
    """Assign each GEO sample (columns: accession, title) to exactly one configured condition.

    Returns the input columns plus validated harmonized fields. Raises MappingError when a sample
    matches zero or several conditions, or when sample IDs are duplicated.
    """
    if samples["accession"].duplicated().any():
        dups = samples.loc[samples["accession"].duplicated(), "accession"].tolist()
        raise MappingError(f"{study_id}: duplicate sample identifiers {dups}")
    conditions = study_cfg.get("conditions", {})
    records = []
    for _, row in samples.iterrows():
        hits = [
            (name, c)
            for name, c in conditions.items()
            if "match_title" in c and re.search(c["match_title"], str(row["title"]), flags=re.IGNORECASE)
        ]
        if len(hits) != 1:
            names = [h[0] for h in hits]
            raise MappingError(f"{study_id}/{row['accession']} '{row['title']}' matched {names or 'nothing'}")
        name, c = hits[0]
        meta = SampleMetadata(
            study_id=study_id,
            sample_id=row["accession"],
            condition=name,
            condition_class=c["condition_class"],
            treatment=c.get("treatment"),
            treatment_duration_days=c.get("treatment_duration_days"),
            withdrawal_duration_days=c.get("withdrawal_duration_days"),
            batch=c.get("batch"),
            technical_replicates=c.get("technical_replicates"),
            cancer_type=study_cfg.get("cancer_type"),
            model=study_cfg.get("model"),
            assay_type=study_cfg.get("assay"),
            original_title=row["title"],
        )
        records.append(meta.model_dump(mode="json"))
    harmonized = pd.DataFrame.from_records(records)
    return samples.rename(columns=lambda c: f"orig_{c}").join(harmonized)
