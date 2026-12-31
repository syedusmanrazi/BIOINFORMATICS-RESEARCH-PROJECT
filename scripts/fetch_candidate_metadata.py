"""Stage A.2 - fetch full GenPept records and metadata for every discovered candidate.

Input : data/metadata/protein_discovery_all.csv (from discover_g_proteins.py)
Output: data/raw/candidates_genpept.gp            raw, unmodified GenPept flat file
        data/metadata/candidates_metadata.csv      one row per record, parsed fields

Also fetches the four core G proteins named by the project (the CDS 'G' of AF212302,
AF017149, JQ001776 and HQ660129) so they are present whether or not the title filter
caught them.
"""

from __future__ import annotations

import csv
import datetime as _dt
import re
from pathlib import Path

from ncbi_utils import efetch_text, feature_qualifiers, parse_genbank

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
META = ROOT / "data" / "metadata"

# Core G proteins verified from the genome records in Phase 2 (CDS gene "G").
CORE_PROTEINS = {
    "AAK29088.1": "AF212302.2 Nipah virus",
    "AAC83193.2": "AF017149.3 Hendra virus",
    "AFP87279.1": "JQ001776.1 Cedar virus",
    "AFH96011.1": "HQ660129.1 Ghana virus",
}

FIELDS = [
    "protein_accession", "locus", "definition", "organism", "strain", "isolate", "country",
    "collection_date", "host", "taxon_xref", "coded_by", "source_genome_accession",
    "protein_product", "length", "is_partial", "is_refseq", "is_swissprot", "annotation_flags",
    "dbsource", "sequence", "is_core", "retrieved_utc",
]


def _qual(rec_features: list, key: str) -> dict[str, str]:
    for feature in rec_features:
        if feature.key == key:
            return feature_qualifiers(feature)
    return {}


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    META.mkdir(parents=True, exist_ok=True)
    now = _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")

    with (META / "protein_discovery_all.csv").open(encoding="utf-8") as handle:
        discovery = list(csv.DictReader(handle))

    wanted = [r for r in discovery
              if r["g_like_title"] == "True" and r["length_ok"] == "True"
              and r["is_structure_chain"] == "False"]
    uids = [r["uid"] for r in wanted]
    acc_by_uid = {r["uid"]: r["accession_version"] for r in discovery}
    have = {acc_by_uid[u] for u in uids}
    extra = [a for a in CORE_PROTEINS if a not in have]
    print(f"candidates={len(uids)}  core proteins not already included={extra}")

    raw_chunks: list[str] = []
    for start in range(0, len(uids), 40):
        raw_chunks.append(efetch_text("protein", ",".join(uids[start:start + 40]), "gp"))
        print(f"  fetched {min(start + 40, len(uids))}/{len(uids)}")
    for acc in extra:
        raw_chunks.append(efetch_text("protein", acc, "gp"))

    raw_text = "\n".join(c.strip("\n") + "\n" for c in raw_chunks)
    (RAW / "candidates_genpept.gp").write_text(raw_text, encoding="utf-8", newline="\n")

    rows = []
    for rec in parse_genbank(raw_text):
        src = _qual(rec.features, "source")
        prot = _qual(rec.features, "Protein")
        cds = _qual(rec.features, "CDS")
        coded_by = cds.get("coded_by", "")
        genome = re.sub(r"^complement\(|\)$", "", coded_by).split(":")[0] if coded_by else ""
        accession = f"{rec.accession[0]}.{rec.version.split('.')[-1]}" if rec.version else rec.accession[0]
        definition = rec.definition
        sequence = rec.sequence
        flags = [flag for flag, pat in (
            ("MAG", r"^MAG"), ("TPA", r"TPA"), ("UNVERIFIED", r"UNVERIFIED"),
            ("PARTIAL", r"partial"), ("HYPOTHETICAL", r"hypothetical")) if re.search(pat, definition, re.I)]
        rows.append({
            "protein_accession": accession,
            "locus": rec.locus,
            "definition": definition,
            "organism": rec.organism,
            "strain": src.get("strain", ""),
            "isolate": src.get("isolate", ""),
            "country": src.get("country", ""),
            "collection_date": src.get("collection_date", ""),
            "host": src.get("host", src.get("isolation_source", "")),
            "taxon_xref": src.get("db_xref", ""),
            "coded_by": coded_by,
            "source_genome_accession": genome,
            "protein_product": prot.get("product", ""),
            "length": len(sequence),
            "is_partial": "partial" in definition.lower(),
            "is_refseq": accession.startswith(("NP_", "YP_", "XP_")),
            "is_swissprot": "swiss" in (rec.comment or "").lower() or "UniProtKB" in str(getattr(rec, "dblinks", "")),
            "annotation_flags": ";".join(flags),
            "dbsource": " ".join(str(getattr(rec, "db_source", "")).split()),
            "sequence": sequence.upper(),
            "is_core": accession in CORE_PROTEINS,
            "retrieved_utc": now,
        })

    out = META / "candidates_metadata.csv"
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} records parsed -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
