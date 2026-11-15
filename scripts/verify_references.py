"""Verify literature-table metadata against Crossref, PubMed and Europe PMC.

For each record in results/tables/literature_comparison.csv:
* DOI present  -> Crossref /works/{doi}
* PMID present -> PubMed esummary (and Europe PMC for the DOI)
* neither      -> Europe PMC search on title words + first author + year
Writes results/tables/reference_verification.csv with the retrieved metadata and a
title-similarity score. Nothing is changed automatically: discrepancies are reviewed and
applied by hand in scripts/build_literature_table.py.
"""

from __future__ import annotations

import re
import time
from difflib import SequenceMatcher
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
UA = {"User-Agent": "DrugResponse-Omics/0.1 (reference verification)"}
S = requests.Session()
S.headers.update(UA)


def norm(t: str) -> str:
    return re.sub(r"[^a-z0-9 ]", "", re.sub(r"<[^>]+>", "", str(t)).lower())


def sim(a: str, b: str) -> float:
    return round(SequenceMatcher(None, norm(a), norm(b)).ratio(), 3)


def clean_title(t: str) -> str:
    return re.sub(r"\s*\[[^\]]*\]\s*", " ", str(t)).replace("...", " ").strip()


def crossref(doi: str) -> dict:
    r = S.get(f"https://api.crossref.org/works/{doi}", timeout=30)
    if r.status_code != 200:
        return {"status": f"crossref HTTP {r.status_code}"}
    m = r.json()["message"]
    auth = m.get("author", [])
    first = f"{auth[0].get('family', '')} {auth[0].get('given', '')}".strip() if auth else ""
    year = (m.get("issued", {}).get("date-parts") or [[None]])[0][0]
    return {"status": "crossref", "r_title": (m.get("title") or [""])[0],
            "r_first_author": first, "r_n_authors": len(auth), "r_year": year,
            "r_venue": (m.get("container-title") or [""])[0] or m.get("publisher", ""),
            "r_volume": m.get("volume", ""), "r_issue": m.get("issue", ""),
            "r_pages": m.get("page", ""), "r_doi": m.get("DOI", doi)}


def europepmc(query: str) -> dict:
    r = S.get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
              params={"query": query, "format": "json", "pageSize": 3, "resultType": "core"},
              timeout=30)
    hits = r.json().get("resultList", {}).get("result", []) if r.status_code == 200 else []
    if not hits:
        return {"status": "europepmc: no hit"}
    h = hits[0]
    return {"status": "europepmc", "r_title": h.get("title", ""),
            "r_first_author": (h.get("authorList", {}).get("author") or [{}])[0].get(
                "fullName", ""),
            "r_n_authors": len(h.get("authorList", {}).get("author", [])),
            "r_year": h.get("pubYear"), "r_venue": h.get("journalInfo", {}).get(
                "journal", {}).get("title", "") or h.get("bookOrReportDetails", {}).get(
                "publisher", ""),
            "r_volume": h.get("journalInfo", {}).get("volume", ""),
            "r_issue": h.get("journalInfo", {}).get("issue", ""),
            "r_pages": h.get("pageInfo", ""), "r_doi": h.get("doi", ""),
            "r_pmid": h.get("pmid", "")}


def main() -> None:
    lit = pd.read_csv(ROOT / "results/tables/literature_comparison.csv")
    rows = []
    for _, r in lit.iterrows():
        ident = str(r.doi_or_id) if pd.notna(r.doi_or_id) else ""
        title = clean_title(r.title)
        if ident.startswith("10."):
            res = crossref(ident)
        elif ident.startswith("PMID:"):
            res = europepmc(f"EXT_ID:{ident[5:]} AND SRC:MED")
        elif ident.startswith("arXiv:"):
            res = europepmc(f'"{ident[6:]}"')
        else:
            words = " ".join(norm(title).split()[:10])
            first = str(r.authors).split()[0].strip(";,")
            res = europepmc(f'TITLE:"{words}" AND PUB_YEAR:{int(r.year)}')
            if res["status"].endswith("no hit"):
                res = europepmc(f'AUTH:"{first}" AND PUB_YEAR:{int(r.year)} AND '
                                f'({" AND ".join(norm(title).split()[:4])})')
        res.update({"id": r.id, "table_title": r.title, "table_authors": r.authors,
                    "table_year": r.year, "table_venue": r.venue, "table_id": ident})
        if "r_title" in res:
            res["title_similarity"] = sim(title, res["r_title"])
            res["year_match"] = str(res.get("r_year")) == str(r.year)
        rows.append(res)
        time.sleep(0.4)
        print(r.id, res["status"], res.get("title_similarity"), "|", res.get("r_title", "")[:70])
    cols = ["id", "status", "title_similarity", "year_match", "table_title", "r_title",
            "table_authors", "r_first_author", "r_n_authors", "table_year", "r_year",
            "table_venue", "r_venue", "r_volume", "r_issue", "r_pages", "table_id", "r_doi",
            "r_pmid"]
    out = pd.DataFrame(rows).reindex(columns=cols)
    out.to_csv(ROOT / "results/tables/reference_verification.csv", index=False)


if __name__ == "__main__":
    main()
