"""GO term enrichment (one-sided hypergeometric) with an explicit, configurable background.

Annotations are propagated up the GO DAG (is_a and part_of) by default. Only genes in the
background are counted, both in the study set and in the annotation table, so the choice of
background (e.g. "genes screened by Berry & Gasch AND present in the GI network") directly
defines the test.
"""

from __future__ import annotations

import gzip
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

NAMESPACE = {"P": "biological_process", "F": "molecular_function", "C": "cellular_component"}


class GODag:
    def __init__(self, terms: dict[str, dict]):
        self.terms = terms
        self._anc: dict[str, frozenset[str]] = {}

    @classmethod
    def from_obo(cls, path: str | Path) -> GODag:
        """Parse an OBO file. Edges: is_a and relationship: part_of. Obsolete terms dropped."""
        terms: dict[str, dict] = {}
        alt: dict[str, str] = {}
        text = Path(path).read_text()
        for stanza in text.split("\n\n"):
            lines = stanza.strip().splitlines()
            if not lines or lines[0].strip() != "[Term]":
                continue
            t: dict = {"parents": set(), "alt_ids": []}
            for line in lines[1:]:
                if ": " not in line:
                    continue
                k, v = line.split(": ", 1)
                v = v.strip()
                if k == "id":
                    t["id"] = v
                elif k == "name":
                    t["name"] = v
                elif k == "namespace":
                    t["namespace"] = v
                elif k == "is_a":
                    t["parents"].add(v.split(" ! ")[0].strip())
                elif k == "relationship" and v.startswith("part_of "):
                    t["parents"].add(v.split()[1])
                elif k == "alt_id":
                    t["alt_ids"].append(v)
                elif k == "is_obsolete" and v == "true":
                    t["obsolete"] = True
            if "id" in t and not t.get("obsolete"):
                terms[t["id"]] = t
                for a in t["alt_ids"]:
                    alt[a] = t["id"]
        dag = cls(terms)
        dag.alt_ids = alt
        return dag

    def resolve(self, go_id: str) -> str | None:
        if go_id in self.terms:
            return go_id
        return getattr(self, "alt_ids", {}).get(go_id)

    def ancestors(self, go_id: str) -> frozenset[str]:
        """The term and all its is_a / part_of ancestors."""
        if go_id in self._anc:
            return self._anc[go_id]
        out = {go_id}
        for p in self.terms.get(go_id, {}).get("parents", ()):
            if p in self.terms:
                out |= self.ancestors(p)
        fs = frozenset(out)
        self._anc[go_id] = fs
        return fs

    def name(self, go_id: str) -> str:
        return self.terms.get(go_id, {}).get("name", "")

    def namespace(self, go_id: str) -> str:
        return self.terms.get(go_id, {}).get("namespace", "")


def read_gaf(path: str | Path, sgdid_to_orf: dict[str, str],
             exclude_evidence: Iterable[str] = ("ND",)) -> pd.DataFrame:
    """Read an SGD GAF 2.x file into (orf, go_id, aspect, evidence). 'NOT' annotations and
    the listed evidence codes are removed. Gene products are mapped via SGDID."""
    cols = ["db", "sgdid", "symbol", "qualifier", "go_id", "ref", "evidence", "with", "aspect",
            "name", "synonyms", "type", "taxon", "date", "assigned_by", "ext", "product_id"]
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", comment="!", header=None, names=cols, dtype=str, quoting=3)
    df = df[~df["qualifier"].fillna("").str.contains("NOT")]
    df = df[~df["evidence"].isin(set(exclude_evidence))]
    df["orf"] = df["sgdid"].map(sgdid_to_orf)
    return df.loc[df["orf"].notna(), ["orf", "go_id", "aspect", "evidence"]].drop_duplicates()


def go_enrichment(genes: Iterable[str], background: Iterable[str], annotations: pd.DataFrame,
                  dag: GODag | None = None, aspect: str = "P", propagate: bool = True,
                  min_size: int = 5, max_size: int = 500, fdr_method: str = "fdr_bh") -> pd.DataFrame:
    """Hypergeometric over-representation test of ``genes`` against ``background``.

    ``annotations``: DataFrame with columns ``orf`` and ``go_id`` (and ``aspect`` if
    ``aspect`` filtering is wanted). Terms are tested if their background size is within
    [min_size, max_size]. Returns one row per tested term sorted by p-value, with BH q-values.
    Study genes outside the background are ignored; the number used is in column ``n_study``.
    """
    bg = pd.Index(pd.unique(np.asarray(list(background))))
    study = pd.Index(pd.unique(np.asarray(list(genes))))
    study = study[study.isin(bg)]
    ann = annotations[annotations["orf"].isin(bg)]
    if aspect is not None and "aspect" in ann.columns:
        ann = ann[ann["aspect"] == aspect]
    if propagate:
        if dag is None:
            raise ValueError("propagate=True requires a GODag")
        rows = []
        for orf, gid in zip(ann["orf"], ann["go_id"]):
            r = dag.resolve(gid)
            if r is None:
                continue
            for a in dag.ancestors(r):
                rows.append((orf, a))
        ann = pd.DataFrame(rows, columns=["orf", "go_id"]).drop_duplicates()
        if aspect is not None:
            ns = NAMESPACE[aspect]
            ann = ann[ann["go_id"].map(dag.namespace) == ns]
            ann = ann[ann["go_id"] != {"P": "GO:0008150", "F": "GO:0003674", "C": "GO:0005575"}[aspect]]
    else:
        ann = ann[["orf", "go_id"]].drop_duplicates()
    term_genes: dict[str, set[str]] = defaultdict(set)
    for orf, gid in zip(ann["orf"], ann["go_id"]):
        term_genes[gid].add(orf)
    N, n = len(bg), len(study)
    sset = set(study)
    recs = []
    for gid, members in term_genes.items():
        K = len(members)
        if K < min_size or K > max_size:
            continue
        hits = sorted(members & sset)
        k = len(hits)
        p = float(hypergeom.sf(k - 1, N, K, n)) if k > 0 else 1.0
        recs.append({"go_id": gid, "name": dag.name(gid) if dag else "", "n_study": n, "n_background": N,
                     "term_size": K, "n_hits": k, "expected": K * n / N if N else np.nan,
                     "fold_enrichment": (k / n) / (K / N) if n and K else np.nan, "p_value": p,
                     "genes": ";".join(hits)})
    out = pd.DataFrame(recs, columns=["go_id", "name", "n_study", "n_background", "term_size", "n_hits",
                                      "expected", "fold_enrichment", "p_value", "genes"])
    if len(out):
        out["q_value"] = multipletests(out["p_value"], method=fdr_method)[1]
    else:
        out["q_value"] = []
    return out.sort_values(["p_value", "go_id"]).reset_index(drop=True)
