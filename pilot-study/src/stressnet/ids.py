"""Identifier harmonisation to SGD systematic ORF names.

Every input identifier gets exactly one output row with a ``mapping_status``:

* ``exact``        - already a current systematic name of an SGD feature
* ``alias``        - an outdated systematic name / alias of exactly one current feature
* ``standard_name``- a gene standard name (e.g. ``HOG1``) of exactly one feature
* ``ambiguous``    - alias or name that points to more than one feature (not resolved)
* ``unmapped``     - not found in SGD_features.tab

Nothing is dropped: callers decide what to do with non-mapped rows and must report them.
"""

from __future__ import annotations

from collections import defaultdict

import pandas as pd

GENE_FEATURE_TYPES = {
    "ORF", "tRNA_gene", "ncRNA_gene", "snoRNA_gene", "snRNA_gene", "rRNA_gene",
    "transposable_element_gene", "pseudogene", "telomerase_RNA_gene", "blocked_reading_frame",
}


class IdMapper:
    def __init__(self, sgd_features: pd.DataFrame):
        f = sgd_features[sgd_features["feature_type"].isin(GENE_FEATURE_TYPES)].copy()
        f = f[f["feature_name"].notna()]
        self.features = f.set_index("feature_name")
        self._current = set(f["feature_name"])
        alias: dict[str, set[str]] = defaultdict(set)
        names: dict[str, set[str]] = defaultdict(set)
        for fn, al, sn in zip(f["feature_name"], f["alias"], f["standard_name"]):
            if isinstance(al, str):
                for a in al.split("|"):
                    a = a.strip()
                    if a:
                        alias[a.upper()].add(fn)
            if isinstance(sn, str):
                names[sn.upper()].add(fn)
        self._alias = dict(alias)
        self._names = dict(names)

    def map_one(self, identifier: str) -> tuple[str | None, str, str]:
        """Return (orf, status, note)."""
        if not isinstance(identifier, str) or not identifier.strip():
            return None, "unmapped", "empty identifier"
        q = identifier.strip()
        if q in self._current:
            return q, "exact", ""
        u = q.upper()
        if u in self._current:
            return u, "exact", "case-normalised"
        for table, status in ((self._alias, "alias"), (self._names, "standard_name")):
            hits = table.get(u)
            if hits:
                if len(hits) == 1:
                    orf = next(iter(hits))
                    return orf, status, f"{q} -> {orf}"
                return None, "ambiguous", f"{q} -> {sorted(hits)}"
        return None, "unmapped", "not found in SGD_features.tab"

    def map_many(self, identifiers) -> pd.DataFrame:
        rows = [(i, *self.map_one(i)) for i in identifiers]
        return pd.DataFrame(rows, columns=["source_id", "orf", "mapping_status", "mapping_note"])

    def standard_name(self, orf: str) -> str | None:
        try:
            v = self.features.at[orf, "standard_name"]
        except KeyError:
            return None
        return v if isinstance(v, str) else None


def orf_from_costanzo_strain(strain_id: str) -> str:
    """Costanzo 2016 strain IDs are '<ORF>_<strain tag>[_<suffix>]', e.g. 'YAL002W_sn273' or
    'YMR186W_sn2174_T30'. ORF names never contain '_', so the ORF is the first field."""
    return strain_id.split("_", 1)[0]
