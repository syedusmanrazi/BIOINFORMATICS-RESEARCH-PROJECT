"""Validate the candidate PDB entries against the RCSB REST API before using them.

The brief forbids claiming that a structure contains an interaction without checking its
chains and annotations. This script does that check: for each candidate entry it retrieves
the entry-level metadata and every polymer entity, and reports the experimental method,
resolution, each chain's description and source organism, and the primary citation.

Nothing here decides which chain is viral or receptor — it reports what RCSB holds so that
the assignment can be made from evidence and recorded.

Output:
    structures/structure_validation.csv    one row per polymer entity
    structures/structure_validation.json   full retrieved payloads (provenance)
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
OUT = ROOT / "structures"
ENTRY_API = "https://data.rcsb.org/rest/v1/core/entry"
ENTITY_API = "https://data.rcsb.org/rest/v1/core/polymer_entity"

# The five entries named in the project brief, plus every entry returned by an RCSB
# full-text search for "henipavirus attachment glycoprotein ephrin" (13 hits, executed
# 2026-12-31), plus two deliberately checked negative controls. Candidate structures are
# not selected from memory: the search result defines the pool, and inclusion in the
# interface analysis is decided from this script's output.
CANDIDATES = [
    ("2VSM", "brief: Nipah G - ephrin-B2 complex"),
    ("3D11", "brief: calls this the Nipah G-ephrin-B3 complex - VERIFY"),
    ("6PDL", "brief: Hendra G - ephrin-B2 complex"),
    ("6P7Y", "brief: Cedar G - ephrin-B2 complex"),
    ("6P7S", "brief: Cedar G - ephrin-B1 complex"),
    ("3D12", "RCSB search hit"),
    ("2VSK", "RCSB search hit"),
    ("4UF7", "RCSB search hit - possible Ghana virus G complex"),
    ("6P72", "RCSB search hit"),
    ("6PD4", "RCSB search hit"),
    ("6THB", "RCSB search hit"),
    ("6THG", "RCSB search hit"),
    ("9DVD", "RCSB search hit"),
    ("2VSY", "negative control: checked blind, expected irrelevant"),
    ("6CMG", "negative control: Hendra G with antibody, not a receptor complex"),
]

HEADERS = {"User-Agent": "henipavirus-evolutionary-study (academic project)"}

FIELDS = [
    "pdb_id", "brief_note", "method", "resolution_A", "deposited_date",
    "entity_id", "chain_ids", "entity_description", "polymer_type",
    "source_organism", "source_taxonomy_id", "sequence_length",
    "uniprot_accessions", "sifts_alignment", "citation_doi", "citation_title",
    "citation_journal", "citation_year", "citation_pubmed", "citation_authors",
    "retrieved_utc",
]


def _sifts(entity: dict[str, Any]) -> str:
    """Summarise SIFTS construct-to-UniProt alignment blocks as 'ACC:entity_beg->ref_beg(len)'.

    This is the authoritative construct-to-full-length offset: it is curated by SIFTS, not
    inferred by us, and it is what makes PDB-to-UniProt residue mapping defensible.
    """
    blocks: list[str] = []
    for align in entity.get("rcsb_polymer_entity_align", []) or []:
        accession = align.get("reference_database_accession", "")
        for region in align.get("aligned_regions", []) or []:
            blocks.append(
                f"{accession}:{region.get('entity_beg_seq_id')}"
                f"->{region.get('ref_beg_seq_id')}({region.get('length')})"
            )
    return ";".join(blocks)


def _get(url: str) -> dict[str, Any] | None:
    """GET with retries. Returns None on a definitive 404 so absence is recorded, not faked."""
    last: Exception | None = None
    for attempt in range(4):
        try:
            response = requests.get(url, timeout=60, headers=HEADERS)
            if response.status_code == 404:
                return None
            response.raise_for_status()
            return response.json()
        except Exception as exc:
            last = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"RCSB request failed after 4 attempts: {url}") from last


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    now = _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")

    rows: list[dict[str, Any]] = []
    payloads: dict[str, Any] = {}

    for pdb_id, note in CANDIDATES:
        entry = _get(f"{ENTRY_API}/{pdb_id}")
        if entry is None:
            print(f"{pdb_id}: NOT FOUND in RCSB — recorded as unavailable")
            rows.append({f: "" for f in FIELDS} | {
                "pdb_id": pdb_id, "brief_note": note,
                "entity_description": "ENTRY NOT FOUND IN RCSB", "retrieved_utc": now})
            continue

        payloads[pdb_id] = {"entry": entry}
        method = ";".join(m.get("method", "") for m in entry.get("exptl", []) or [])
        resolution = (entry.get("rcsb_entry_info", {}) or {}).get("resolution_combined") or []
        citation = entry.get("rcsb_primary_citation", {}) or {}
        n_entities = (entry.get("rcsb_entry_info", {}) or {}).get("polymer_entity_count", 0)

        print(f"\n{pdb_id}  {method}  {resolution}  entities={n_entities}")
        print(f"   title: {(entry.get('struct', {}) or {}).get('title', '')[:120]}")
        print(f"   cite:  {citation.get('rcsb_journal_abbrev', '')} {citation.get('year', '')} "
              f"doi={citation.get('pdbx_database_id_DOI', '(none)')}")

        for entity_id in range(1, int(n_entities) + 1):
            ent = _get(f"{ENTITY_API}/{pdb_id}/{entity_id}")
            if ent is None:
                continue
            payloads[pdb_id].setdefault("entities", {})[str(entity_id)] = ent

            poly = ent.get("entity_poly", {}) or {}
            info = ent.get("rcsb_polymer_entity", {}) or {}
            source = ent.get("rcsb_entity_source_organism", []) or []
            ids = ent.get("rcsb_polymer_entity_container_identifiers", {}) or {}

            row = {
                "pdb_id": pdb_id,
                "brief_note": note,
                "method": method,
                "resolution_A": resolution[0] if resolution else "",
                "deposited_date": (entry.get("rcsb_accession_info", {}) or {}).get("deposit_date", ""),
                "entity_id": entity_id,
                "chain_ids": ";".join(ids.get("auth_asym_ids", []) or []),
                "entity_description": info.get("pdbx_description", ""),
                "polymer_type": poly.get("rcsb_entity_polymer_type", ""),
                "source_organism": ";".join(
                    s.get("scientific_name", "") for s in source),
                "source_taxonomy_id": ";".join(
                    str(s.get("ncbi_taxonomy_id", "")) for s in source),
                "sequence_length": len(poly.get("pdbx_seq_one_letter_code_can", "") or ""),
                "uniprot_accessions": ";".join(ids.get("uniprot_ids", []) or []),
                "sifts_alignment": _sifts(ent),
                "citation_doi": citation.get("pdbx_database_id_DOI", ""),
                "citation_title": citation.get("title", ""),
                "citation_journal": citation.get("rcsb_journal_abbrev", ""),
                "citation_year": citation.get("year", ""),
                "citation_pubmed": citation.get("pdbx_database_id_PubMed", ""),
                "citation_authors": "; ".join(citation.get("rcsb_authors", []) or []),
                "retrieved_utc": now,
            }
            rows.append(row)
            print(f"      entity {entity_id} chains={row['chain_ids']:<8} "
                  f"len={row['sequence_length']:<5} {row['entity_description'][:46]:<46} "
                  f"[{row['source_organism'][:28]}] {row['uniprot_accessions']:<10} "
                  f"SIFTS {row['sifts_alignment']}")
            time.sleep(0.2)
        time.sleep(0.3)

    with (OUT / "structure_validation.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    (OUT / "structure_validation.json").write_text(
        json.dumps(payloads, indent=2), encoding="utf-8")

    print(f"\n{len(rows)} entity rows -> {OUT / 'structure_validation.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
