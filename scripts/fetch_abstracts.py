"""Fetch full Europe PMC core records (including abstracts) for an explicit DOI list.

Used to curate references/literature_review.csv. The review's Methods / Findings /
Limitations columns are written from these abstracts, so the curation is grounded in the
papers rather than in recollection.

Usage:
    python scripts/fetch_abstracts.py            # uses CURATED below
    python scripts/fetch_abstracts.py 10.1/x ... # ad-hoc DOIs
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[1]
REFS = ROOT / "references"
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
HEADERS = {"User-Agent": "henipavirus-evolutionary-study (academic project)"}

CURATED = [
    "10.1038/NSMB.1435",
    "10.1073/pnas.0804797105",
    "10.1128/jvi.01344-08",
    "10.1073/pnas.1911773116",
    "10.26508/lsa.201900578",
    "10.1371/journal.pone.0048742",
    "10.1038/s41467-017-00863-3",
    "10.1128/jvi.01838-23",
    "10.1128/jvi.00621-23",
    "10.1038/s41467-024-45202-5",
    "10.1016/j.str.2024.05.003",
    "10.3390/v13030517",
    "10.3390/v11090800",
    "10.1128/jvi.00317-10",
    "10.3201/eid3103.241134",
    "10.1128/jvi.00921-22",
    "10.3390/v17040573",
    "10.1111/1348-0421.13098",
    "10.1056/NEJMc2202705",
    "10.1080/21505594.2023.2273684",
]


def fetch(doi: str) -> dict[str, Any] | None:
    for attempt in range(4):
        try:
            response = requests.get(
                API,
                params={"query": f'DOI:"{doi}"', "format": "json", "resultType": "core",
                        "pageSize": 1},
                timeout=60, headers=HEADERS,
            )
            response.raise_for_status()
            hits = response.json().get("resultList", {}).get("result", [])
            return hits[0] if hits else None
        except Exception:
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Europe PMC lookup failed for DOI {doi}")


def main(argv: list[str]) -> int:
    # Abstracts contain non-cp1252 characters (e.g. U+223C TILDE OPERATOR). Windows'
    # default console encoding cannot represent them, which would abort mid-run.
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except (AttributeError, OSError):
        pass
    REFS.mkdir(parents=True, exist_ok=True)
    dois = argv[1:] or CURATED
    out: dict[str, Any] = {}
    missing: list[str] = []

    for doi in dois:
        record = fetch(doi)
        if record is None:
            missing.append(doi)
            print(f"\n### {doi}\nNOT FOUND IN EUROPE PMC — do not cite from this path\n")
            continue
        out[doi] = record
        print(f"\n### {doi}")
        print(f"TITLE   : {record.get('title', '').rstrip('.')}")
        print(f"JOURNAL : {(record.get('journalInfo', {}) or {}).get('journal', {}).get('title', '')} "
              f"{record.get('pubYear', '')}")
        print(f"AUTHORS : {record.get('authorString', '')[:160]}")
        print(f"TYPES   : {';'.join((record.get('pubTypeList', {}) or {}).get('pubType', []) or [])}")
        abstract = (record.get("abstractText") or "(no abstract in Europe PMC)")
        abstract = abstract.replace("<h4>", " [").replace("</h4>", "] ")
        print(f"ABSTRACT: {abstract}")
        time.sleep(0.4)

    (REFS / "curated_records.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n\nRetrieved {len(out)}/{len(dois)}. Missing: {missing or 'none'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
