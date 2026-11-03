"""Identifier harmonisation for cell lines and compounds.

Cell lines are matched across sources with a fixed priority of identifiers:

1. Sanger model ID (``SIDM...``)   — shared by GDSC and DepMap ``Model.csv``
2. COSMIC cell-line ID            — GDSC ``COSMIC_ID`` / DepMap ``COSMICID``
3. Cellosaurus accession (RRID)   — DepMap ``RRID`` / Cell Model Passports
4. Normalised cell-line name      — fallback only, flagged ``name`` in the output

Every input record appears in the mapping table, matched or not, with the method used.
Unmatched records are never dropped silently.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Iterable

import pandas as pd

logger = logging.getLogger(__name__)

_NON_ALNUM = re.compile(r"[^A-Z0-9]")


def normalize_cell_line_name(name: object) -> str:
    """Upper-case and strip non-alphanumerics: 'MDA-MB-231' -> 'MDAMB231'.

    Returns '' for missing values. This is the same convention as DepMap's
    ``StrippedCellLineName`` and CTRP's ``ccl_name``.
    """
    if name is None or (isinstance(name, float) and pd.isna(name)):
        return ""
    return _NON_ALNUM.sub("", str(name).upper())


def normalize_drug_name(name: object) -> str:
    """Lower-case and strip non-alphanumerics for compound-name comparison."""
    if name is None or (isinstance(name, float) and pd.isna(name)):
        return ""
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def _clean_id(value: object) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return ""
    text = str(value).strip()
    if text.endswith(".0") and text[:-2].isdigit():  # COSMIC IDs read as float
        text = text[:-2]
    return text


def map_cell_lines(
    source: pd.DataFrame,
    reference: pd.DataFrame,
    *,
    source_cols: dict[str, str],
    reference_cols: dict[str, str],
    source_label: str,
) -> pd.DataFrame:
    """Map source cell lines onto a reference table (normally DepMap ``Model.csv``).

    Parameters
    ----------
    source, reference
        Tables with one row per cell line.
    source_cols, reference_cols
        Mapping from the canonical keys ``id`` (source/reference primary key), ``sanger``,
        ``cosmic``, ``rrid`` and ``name`` to column names. Keys may be omitted when a
        table lacks that identifier; ``id`` and ``name`` are required.
    source_label
        Name of the source dataset, recorded in the output.

    Returns
    -------
    DataFrame with columns ``source``, ``source_id``, ``source_name``, ``reference_id``,
    ``reference_name``, ``match_method`` (``sanger``/``cosmic``/``rrid``/``name``/
    ``unmatched``/``ambiguous``) and ``n_candidates``.
    """
    for cols, label in ((source_cols, "source"), (reference_cols, "reference")):
        missing = {"id", "name"} - cols.keys()
        if missing:
            raise ValueError(f"{label}_cols must define {sorted(missing)}")

    ref = reference.copy()
    lookups: dict[str, dict[str, list[str]]] = {}
    for key in ("sanger", "cosmic", "rrid", "name"):
        col = reference_cols.get(key)
        if col is None or col not in ref.columns:
            continue
        values = ref[col].map(normalize_cell_line_name if key == "name" else _clean_id)
        table: dict[str, list[str]] = {}
        for value, rid in zip(values, ref[reference_cols["id"]].astype(str), strict=True):
            if value:
                table.setdefault(value, []).append(rid)
        lookups[key] = table
    ref_names = dict(zip(ref[reference_cols["id"]].astype(str),
                         ref[reference_cols["name"]].astype(str), strict=True))

    records = []
    for _, row in source.iterrows():
        sid = _clean_id(row[source_cols["id"]])
        sname = str(row[source_cols["name"]])
        method, hits = "unmatched", []
        for key in ("sanger", "cosmic", "rrid", "name"):
            col = source_cols.get(key)
            if col is None or col not in source.columns or key not in lookups:
                continue
            raw = row[col]
            value = normalize_cell_line_name(raw) if key == "name" else _clean_id(raw)
            if value and value in lookups[key]:
                hits = sorted(set(lookups[key][value]))
                method = key
                break
        if len(hits) > 1:
            method = "ambiguous"
        rid = hits[0] if len(hits) == 1 else ""
        records.append({
            "source": source_label,
            "source_id": sid,
            "source_name": sname,
            "reference_id": rid,
            "reference_name": ref_names.get(rid, ""),
            "match_method": method,
            "n_candidates": len(hits),
        })
    out = pd.DataFrame.from_records(records)
    counts = out["match_method"].value_counts().to_dict()
    logger.info("%s cell-line mapping: %s", source_label, counts)
    return out


def map_names_tiered(
    names: Iterable[str],
    reference: pd.DataFrame,
    *,
    id_col: str,
    tiers: list[tuple[str, str]],
    source_label: str,
) -> pd.DataFrame:
    """Map free-text cell-line names to reference IDs using ordered name tiers.

    ``tiers`` is a list of ``(column, kind)`` with kind ``exact`` (whole value),
    ``prefix`` (text before the first '_', e.g. CCLE IDs ``HCC1143_BREAST``) or
    ``list`` (semicolon/comma-separated synonyms). The first tier giving exactly one
    reference ID wins; a tier with several IDs is recorded as ambiguous only if no later
    tier resolves it. This prevents e.g. 'HCC1143' matching the matched-normal line
    'HCC1143-BL' (CCLE ID 'HCC1143_MATCHED_NORMAL_TISSUE') when an exact name exists.
    """
    lookups: list[tuple[str, dict[str, set[str]]]] = []
    for col, kind in tiers:
        table: dict[str, set[str]] = {}
        for rid, raw in zip(reference[id_col].astype(str), reference[col], strict=True):
            if raw is None or (isinstance(raw, float) and pd.isna(raw)):
                continue
            if kind == "exact":
                values = [raw]
            elif kind == "prefix":
                values = [str(raw).split("_")[0]]
            elif kind == "list":
                values = re.split(r"[;,]", str(raw))
            else:
                raise ValueError(f"Unknown tier kind {kind}")
            for v in values:
                key = normalize_cell_line_name(v)
                if key:
                    table.setdefault(key, set()).add(rid)
        lookups.append((f"{col}:{kind}", table))

    records = []
    for name in dict.fromkeys(names):
        key = normalize_cell_line_name(name)
        method, rid, n = "unmatched", "", 0
        first_ambiguous = None
        for label, table in lookups:
            hits = table.get(key, set())
            if len(hits) == 1:
                method, rid, n = label, next(iter(hits)), 1
                break
            if len(hits) > 1 and first_ambiguous is None:
                first_ambiguous = (label, len(hits))
        if not rid and first_ambiguous:
            method, n = f"ambiguous({first_ambiguous[0]})", first_ambiguous[1]
        records.append({"source": source_label, "source_id": name, "source_name": name,
                        "reference_id": rid, "match_method": method, "n_candidates": n})
    out = pd.DataFrame.from_records(records)
    logger.info("%s name mapping: %s", source_label, out["match_method"].value_counts().to_dict())
    return out


def find_compound_records(
    compounds: pd.DataFrame,
    synonyms: Iterable[str],
    *,
    id_col: str,
    name_col: str,
    synonym_col: str | None = None,
) -> pd.DataFrame:
    """Return every compound row whose name or synonym list matches one of ``synonyms``.

    Matching is exact on normalised names (no substring matching, so 'paclitaxel' will not
    match 'nab-paclitaxel' unless that synonym is listed). All matches are returned for
    review; choosing among several IDs is a documented curation decision, not automatic.
    """
    targets = {normalize_drug_name(s) for s in synonyms if normalize_drug_name(s)}
    hits = []
    for _, row in compounds.iterrows():
        names = {normalize_drug_name(row[name_col])}
        if synonym_col and synonym_col in compounds.columns and pd.notna(row[synonym_col]):
            names |= {normalize_drug_name(s) for s in re.split(r"[,;|]", str(row[synonym_col]))}
        matched = sorted(names & targets)
        if matched:
            hits.append({"compound_id": _clean_id(row[id_col]),
                         "compound_name": row[name_col],
                         "matched_on": ";".join(matched)})
    return pd.DataFrame(hits, columns=["compound_id", "compound_name", "matched_on"])
