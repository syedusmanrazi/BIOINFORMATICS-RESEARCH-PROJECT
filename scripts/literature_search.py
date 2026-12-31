"""Structured literature search against the Europe PMC REST API.

Every record in the output comes back from Europe PMC with its own DOI, journal, year and
author list. Nothing is transcribed by hand and nothing is inferred, so a fabricated
citation cannot enter the project through this path.

Output:
    references/literature_search_raw.csv   every hit, deduplicated by DOI/PMID
    references/literature_search_log.json  the exact queries, dates and hit counts

Curation into references/literature_review.csv is a separate, deliberate step.
"""

from __future__ import annotations

import csv
import datetime as _dt
import json
import time
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[1]
REFS = ROOT / "references"
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

QUERIES: list[tuple[str, str]] = [
    ("core_structure_nipah",
     'TITLE_ABS:"Nipah" AND TITLE_ABS:"ephrin" AND TITLE_ABS:"structure"'),
    ("henipavirus_g_ephrin",
     'TITLE_ABS:"henipavirus" AND TITLE_ABS:"ephrin"'),
    ("attachment_glycoprotein_receptor",
     '(TITLE_ABS:"Nipah" OR TITLE_ABS:"Hendra") AND TITLE_ABS:"attachment glycoprotein"'),
    ("cedar_virus_receptor",
     'TITLE_ABS:"Cedar virus"'),
    ("langya_virus",
     'TITLE_ABS:"Langya"'),
    ("mojiang_virus",
     'TITLE_ABS:"Mojiang"'),
    ("ghana_bat_virus",
     'TITLE_ABS:"Ghanaian bat" OR TITLE_ABS:"Ghana virus" OR TITLE_ABS:"GhV"'),
    ("henipavirus_conservation_evolution",
     'TITLE_ABS:"henipavirus" AND (TITLE_ABS:"evolution" OR TITLE_ABS:"conservation" OR TITLE_ABS:"phylogen*")'),
    ("receptor_binding_residue_conservation",
     'TITLE_ABS:"receptor-binding" AND TITLE_ABS:"conservation" AND TITLE_ABS:"virus"'),
    ("ephrin_b2_b3_tropism",
     'TITLE_ABS:"ephrin-B2" AND TITLE_ABS:"Nipah"'),
    ("henipavirus_diversity_bats",
     'TITLE_ABS:"henipavirus" AND TITLE_ABS:"bat" AND TITLE_ABS:"diversity"'),
    ("g_glycoprotein_structure_general",
     'TITLE_ABS:"paramyxovirus" AND TITLE_ABS:"attachment" AND TITLE_ABS:"receptor binding"'),
]

FIELDS = [
    "query_label", "pmid", "pmcid", "doi", "title", "authors", "year",
    "journal", "pub_type", "is_open_access", "cited_by_count", "source_url",
    "retrieved_utc",
]


def _search(query: str, page_size: int = 25) -> list[dict[str, Any]]:
    """One Europe PMC query with retries and polite rate limiting."""
    params = {
        "query": query,
        "format": "json",
        "pageSize": page_size,
        "resultType": "core",
    }
    # Note: Europe PMC returns HTTP 503 for `sort=CITED_BY desc` (verified against the
    # live API). Results are therefore sorted locally on citedByCount instead.
    last_error: Exception | None = None
    for attempt in range(4):
        try:
            response = requests.get(
                API, params=params, timeout=60,
                headers={"User-Agent": "henipavirus-evolutionary-study (academic project)"},
            )
            response.raise_for_status()
            return response.json().get("resultList", {}).get("result", [])
        except Exception as exc:  # network / HTTP / JSON
            last_error = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Europe PMC query failed after 4 attempts: {query!r}") from last_error


def _row(label: str, rec: dict[str, Any], now: str) -> dict[str, str]:
    author_string = rec.get("authorString") or ""
    pmid = rec.get("pmid", "")
    doi = rec.get("doi", "")
    if doi:
        url = f"https://doi.org/{doi}"
    elif pmid:
        url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    else:
        url = ""
    return {
        "query_label": label,
        "pmid": pmid,
        "pmcid": rec.get("pmcid", ""),
        "doi": doi,
        "title": (rec.get("title") or "").rstrip("."),
        "authors": author_string,
        "year": rec.get("pubYear", ""),
        "journal": (rec.get("journalInfo", {}) or {}).get("journal", {}).get("title", ""),
        "pub_type": ";".join((rec.get("pubTypeList", {}) or {}).get("pubType", []) or []),
        "is_open_access": rec.get("isOpenAccess", ""),
        "cited_by_count": str(rec.get("citedByCount", "")),
        "source_url": url,
        "retrieved_utc": now,
    }


def main() -> int:
    REFS.mkdir(parents=True, exist_ok=True)
    now = _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")

    seen: set[str] = set()
    rows: list[dict[str, str]] = []
    log: list[dict[str, Any]] = []

    for label, query in QUERIES:
        results = _search(query)
        kept = 0
        for rec in results:
            key = rec.get("doi") or rec.get("pmid") or rec.get("id") or ""
            if not key or key in seen:
                continue
            seen.add(key)
            rows.append(_row(label, rec, now))
            kept += 1
        log.append({"label": label, "query": query, "hits_returned": len(results),
                    "new_unique_kept": kept, "retrieved_utc": now})
        print(f"{label:<38} hits={len(results):>3}  new={kept:>3}")
        time.sleep(0.5)

    rows.sort(key=lambda r: int(r["cited_by_count"] or 0), reverse=True)

    out_csv = REFS / "literature_search_raw.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    (REFS / "literature_search_log.json").write_text(
        json.dumps({"api": API, "queries": log, "unique_records": len(rows)}, indent=2),
        encoding="utf-8",
    )

    missing_doi = sum(1 for r in rows if not r["doi"])
    print(f"\n{len(rows)} unique records -> {out_csv}")
    print(f"records without a DOI: {missing_doi}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
