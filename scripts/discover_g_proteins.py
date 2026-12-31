"""Stage A.1 - discover candidate G-protein records in NCBI Protein.

Queries every protein record under the genus Henipavirus (NCBI Taxonomy txid 260964) plus Langya (2971765) and Mojiang (1474807) virus taxa,
retrieves record summaries, and applies explicit, documented rules to flag likely
attachment-glycoprotein (G) records. Nothing is deleted: every summary is written to
data/metadata/protein_discovery_all.csv together with the flags and the reason for them.

Rules (applied to the NCBI title and length only; metadata and sequence are verified in
the next step, and again in QC):
  is_structure_chain : accession looks like a PDB chain (e.g. 4UF7_A) - structures are
                       handled separately from the sequence dataset.
  g_like_title       : title names an attachment glycoprotein / G protein / hemagglutinin-
                       neuraminidase / bare "glycoprotein", and is NOT a fusion, nucleo-,
                       phospho-, matrix or polymerase protein.
  length_ok          : 540-700 aa (full-length henipavirus G is ~600-690 aa).
"""

from __future__ import annotations

import csv
import datetime as _dt
import re
from pathlib import Path

from ncbi_utils import esearch, esummary

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "data" / "metadata"
# Genus Henipavirus (260964) does not contain every project target in NCBI's Entrez taxonomy
# tree: Langya virus (2971765) and Mojiang virus (1474807) are returned only when queried by
# their own taxids (found by a direct search on 2026-12-31 after the genus query missed them).
TAXIDS = ["260964", "2971765", "1474807"]

PDB_CHAIN = re.compile(r"^[0-9][A-Za-z0-9]{3}_[A-Za-z0-9]+$")
G_TITLE = re.compile(r"attachment|glycoprotein|hemagglutinin|\bG protein\b|\bprotein G\b", re.I)
NOT_G = re.compile(r"fusion|nucleo|phospho|matrix|polymerase|large protein|\bF protein\b|"
                   r"nonstructural|V protein|W protein|C protein", re.I)


def main() -> int:
    META.mkdir(parents=True, exist_ok=True)
    now = _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")

    found = esearch("protein", " OR ".join(f"txid{t}[Organism:exp]" for t in TAXIDS), retmax=8000)
    ids = found["IdList"]
    print(f"NCBI Protein records under Henipavirus: count={found['Count']}, ids retrieved={len(ids)}")
    if int(found["Count"]) != len(ids):
        raise SystemExit("Retrieved ID list is shorter than the reported count; raise retmax.")

    summaries = esummary("protein", ids)
    rows = []
    for s in summaries:
        accession = str(s.get("AccessionVersion", ""))
        title = str(s.get("Title", ""))
        length = int(s.get("Length", 0))
        is_chain = bool(PDB_CHAIN.match(accession))
        g_like = bool(G_TITLE.search(title)) and not NOT_G.search(title)
        rows.append({
            "uid": str(s.get("Id", "")),
            "accession_version": accession,
            "title": title,
            "length": length,
            "taxid": str(s.get("TaxId", "")),
            "create_date": str(s.get("CreateDate", "")),
            "is_structure_chain": is_chain,
            "g_like_title": g_like,
            "length_ok": 540 <= length <= 700,
            "retrieved_utc": now,
        })

    out = META / "protein_discovery_all.csv"
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    candidates = [r for r in rows if r["g_like_title"] and r["length_ok"] and not r["is_structure_chain"]]
    print(f"summaries={len(rows)}  structure chains={sum(r['is_structure_chain'] for r in rows)}  "
          f"G-like title={sum(r['g_like_title'] for r in rows)}  "
          f"G-like + length ok + not chain = {len(candidates)}")
    print(f"-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
