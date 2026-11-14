"""Documented literature search (Europe PMC REST API) for the novelty assessment.

Europe PMC indexes PubMed/MEDLINE, PMC and preprint servers (bioRxiv, medRxiv). Each query is run
as written below, restricted to 2015-2026; every record is kept with the query that found it.
Records are de-duplicated (DOI, else PMID, else title) and pre-screened with explicit keyword rules
on title + abstract. The pre-screen only prioritises records for manual screening; it does not
exclude anything from the saved record set.

Outputs (reports/novelty/systematic_search/):
  queries.csv            query id, text, hit count, retrieval time (UTC)
  records.csv.gz         every retrieved record (de-duplicated) with pre-screen flags
  shortlist.csv          records passing the pre-screen, for manual screening
"""

from __future__ import annotations

import json
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import UTC, datetime

import pandas as pd

from drug_memory_atlas.config import REPORTS_DIR

OUT = REPORTS_DIR / "novelty" / "systematic_search"
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
YEARS = "PUB_YEAR:[2015 TO 2026]"
TA = "TITLE_ABS:"  # every concept group must match in the title or abstract (not full text)
CANCER = TA + "(cancer OR tumor OR tumour OR carcinoma OR melanoma OR leukemia OR leukaemia)"
PERSISTER = TA + '("drug-tolerant persister" OR "drug tolerant persister" OR "persister cells" OR "drug tolerance")'
WITHDRAWAL = TA + (
    '(withdrawal OR "drug holiday" OR "drug removal" OR "drug release" OR rechallenge OR re-challenge OR '
    'reversib* OR regrowth OR "drug-free")'
)
SINGLE_CELL = TA + '("single-cell" OR "single cell" OR scRNA-seq)'
LINEAGE = TA + '("lineage tracing" OR "lineage barcod*" OR "cellular barcod*" OR "clonal barcod*" OR barcoding)'
QUERIES = {
    "Q1_persister_withdrawal_singlecell": f"{PERSISTER} AND {WITHDRAWAL} AND {SINGLE_CELL}",
    "Q2_lineage_tracing_resistance": (
        f"{LINEAGE} AND {CANCER} AND {TA}(resistance OR persister OR tolerance) AND {SINGLE_CELL}"
    ),
    "Q3_memory_after_withdrawal": (
        f'{TA}("cellular memory" OR "transcriptional memory" OR "non-genetic memory" OR "drug memory" OR '
        f'"epigenetic memory" OR "memory of treatment") AND {CANCER} AND {WITHDRAWAL}'
    ),
    "Q4_selection_vs_state": (
        f'{TA}("clonal selection" OR "pre-existing") AND {TA}("cell state" OR "cell-state" OR plasticity OR adaptive) '
        f"AND {CANCER} AND {TA}(resistance OR persister) AND {LINEAGE}"
    ),
    "Q5_computational_framework": (
        f'{PERSISTER} AND {TA}(reanalysis OR re-analysis OR "meta-analysis" OR "integrative analysis" OR '
        f'"computational framework" OR "public data" OR "publicly available" OR "data sets" OR datasets) '
        f"AND {WITHDRAWAL}"
    ),
}
# Pre-screen rules on lower-cased title + abstract (documented, deterministic).
RULES = {
    "mentions_withdrawal": (
        r"withdraw|drug holiday|drug[- ]free|drug removal|drug release|re-?challeng|regrowth|wash-?out"
    ),
    "mentions_singlecell_or_lineage": r"single[- ]cell|scrna|lineage|barcod|clonal",
    "mentions_reanalysis_or_framework": r"re-?analy|meta-analy|public(?:ly)? (?:available )?data|framework|integrat",
    "is_review": r"\breview\b|overview|perspective",
}


def fetch(query: str, page_size: int = 1000, max_records: int = 5000) -> tuple[int, list[dict]]:
    params = {
        "query": f"({query}) AND {YEARS}",
        "format": "json",
        "resultType": "core",
        "pageSize": page_size,
        "cursorMark": "*",
    }
    out, hit_count = [], 0
    while True:
        url = API + "?" + urllib.parse.urlencode(params)
        for attempt in range(4):
            try:
                with urllib.request.urlopen(url, timeout=120) as r:
                    data = json.load(r)
                break
            except Exception:  # retried with backoff; the final failure is raised
                if attempt == 3:
                    raise
                time.sleep(2 ** (attempt + 1))
        hit_count = int(data.get("hitCount", 0))
        batch = data.get("resultList", {}).get("result", [])
        out += batch
        nxt = data.get("nextCursorMark")
        if not batch or not nxt or nxt == params["cursorMark"] or len(out) >= max_records:
            return hit_count, out
        params["cursorMark"] = nxt


def flatten(r: dict, qid: str) -> dict:
    return {
        "query": qid,
        "id": r.get("id"),
        "source": r.get("source"),
        "pmid": r.get("pmid"),
        "doi": (r.get("doi") or "").lower(),
        "title": r.get("title"),
        "journal": (r.get("journalInfo") or {}).get("journal", {}).get("title")
        or r.get("bookOrReportDetails", {}).get("publisher"),
        "year": r.get("pubYear"),
        "pub_type": "; ".join((r.get("pubTypeList") or {}).get("pubType", [])),
        "is_preprint": r.get("source") == "PPR",
        "abstract": re.sub(r"<[^>]+>", " ", r.get("abstractText") or ""),
    }


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    qrows, recs = [], []
    for qid, q in QUERIES.items():
        n, results = fetch(q)
        qrows.append(
            {
                "query_id": qid,
                "query": f"({q}) AND {YEARS}",
                "hit_count": n,
                "retrieved": len(results),
                "retrieved_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            }
        )
        recs += [flatten(r, qid) for r in results]
        print(f"{qid}: {n} hits, {len(results)} retrieved", flush=True)
    pd.DataFrame(qrows).to_csv(OUT / "queries.csv", index=False)

    df = pd.DataFrame(recs)
    df["key"] = df.doi.where(df.doi != "", df.pmid.fillna("").where(df.pmid.notna(), df.title.str.lower()))
    queries_per_key = df.groupby("key").query.agg(lambda s: ";".join(sorted(set(s))))
    df = df.drop_duplicates("key").set_index("key")
    df["queries"] = queries_per_key
    df = df.drop(columns="query").reset_index()
    text = (df.title.fillna("") + " " + df.abstract.fillna("")).str.lower()
    for name, pat in RULES.items():
        df[name] = text.str.contains(pat, regex=True)
    df["shortlist"] = (df.mentions_withdrawal & df.mentions_singlecell_or_lineage) | (
        df.mentions_reanalysis_or_framework & df.mentions_withdrawal
    )
    df.to_csv(OUT / "records.csv.gz", index=False)
    short = df[df.shortlist].sort_values(["year", "title"], ascending=[False, True])
    short[
        ["doi", "pmid", "title", "journal", "year", "pub_type", "is_preprint", "queries", "is_review", "abstract"]
    ].to_csv(OUT / "shortlist.csv", index=False)
    print(f"unique records: {len(df)}; shortlist: {len(short)} ({int(short.is_review.sum())} flagged as reviews)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
