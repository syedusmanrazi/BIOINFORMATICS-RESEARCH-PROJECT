"""Stage A.4 - verify the selected G proteins against their source genomes and write the
master accession manifest.

For each selected protein the source nucleotide record is fetched (raw GenBank saved under
data/raw/genomes/), the CDS whose /protein_id matches is located, and its /translation is
compared with the protein record's sequence. A mismatch, a missing CDS, or a CDS whose
gene/product does not look like G is reported in `verification` rather than hidden.

Outputs
  data/raw/genomes/<accession>.gb           raw GenBank records (not edited)
  data/raw/selected_g_proteins.fasta        protein sequences exactly as retrieved
  data/metadata/master_manifest.csv         one row per selected sequence, full provenance
"""

from __future__ import annotations

import csv
import datetime as _dt
import re
from pathlib import Path

from fasta_io import write_fasta
from ncbi_utils import efetch_text, feature_qualifiers, parse_genbank

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "data" / "metadata"
RAW = ROOT / "data" / "raw"
GENOMES = RAW / "genomes"

G_PRODUCT = re.compile(r"attachment|glycoprotein|hemagglutinin|\bG\b", re.I)
NOT_G = re.compile(r"fusion|nucleo|phospho|matrix|polymerase", re.I)

FIELDS = [
    "seq_id", "species", "organism_name", "strain_or_isolate", "protein_accession",
    "source_genome_accession", "genome_definition", "country", "collection_date", "collection_year",
    "host", "length", "annotation_source", "evidence_status", "cds_location", "cds_gene",
    "cds_product", "translation_matches_protein", "verification", "selection_reason",
    "protein_url", "genome_url", "retrieval_date_utc", "sequence",
]


def first_year(date_text: str) -> str:
    m = re.search(r"(1[89]\d\d|20\d\d)", date_text or "")
    return m.group(1) if m else ""


def main() -> int:
    GENOMES.mkdir(parents=True, exist_ok=True)
    now = _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")

    with (META / "candidates_metadata.csv").open(encoding="utf-8") as handle:
        cand = {r["protein_accession"]: r for r in csv.DictReader(handle)}
    with (META / "selection_log.csv").open(encoding="utf-8") as handle:
        selected = [r for r in csv.DictReader(handle) if r["selected"] == "True"]

    group_order = ["Nipah", "Hendra", "Cedar", "Ghana", "Langya", "Mojiang"]
    selected.sort(key=lambda r: (group_order.index(r["group"]), r["is_core"] != "True", r["protein_accession"]))

    manifest, counters = [], {g: 0 for g in group_order}
    for sel in selected:
        acc = sel["protein_accession"]
        meta = cand[acc]
        genome_acc = meta["source_genome_accession"]
        verification, cds_loc, cds_gene, cds_prod, match = [], "", "", "", "no_genome"
        genome_def = country = date = host = isolate = ""

        if not genome_acc:
            verification.append("no source genome accession in protein record")
        else:
            gb_path = GENOMES / f"{genome_acc}.gb"
            if not gb_path.exists():
                gb_path.write_text(efetch_text("nuccore", genome_acc, "gb"), encoding="utf-8", newline="\n")
            rec = parse_genbank(gb_path.read_text(encoding="utf-8"))[0]
            genome_def = rec.definition
            src = next((feature_qualifiers(f) for f in rec.features if f.key == "source"), {})
            country, date, host = (src.get("country") or src.get("geo_loc_name", "")), src.get("collection_date", ""), src.get("host", src.get("isolation_source", ""))
            isolate = src.get("isolate", src.get("strain", ""))
            base = acc.split(".")[0]
            hit = None
            for f in rec.features:
                if f.key == "CDS":
                    q = feature_qualifiers(f)
                    if q.get("protein_id", "").split(".")[0] == base:
                        hit, cds_loc = q, f.location
                        break
            if hit is None:
                verification.append("no CDS with matching /protein_id in source genome")
                match = "no_cds"
            else:
                cds_gene, cds_prod = hit.get("gene", ""), hit.get("product", "")
                match = "yes" if hit.get("translation", "").upper() == meta["sequence"] else "NO"
                if match == "NO":
                    verification.append("CDS translation differs from protein record sequence")
                if NOT_G.search(cds_prod) or not (G_PRODUCT.search(cds_prod) or cds_gene.upper() == "G"):
                    verification.append(f"CDS product/gene does not look like G: {cds_gene} / {cds_prod}")

        counters[sel["group"]] += 1
        evidence = ("RefSeq" if meta["is_refseq"] == "True" else "GenBank submission")
        if "MAG" in meta["annotation_flags"]:
            evidence += " (metagenome-assembled, MAG)"
        manifest.append({
            "seq_id": f"{sel['group']}_{counters[sel['group']]:02d}",
            "species": sel["group"],
            "organism_name": meta["organism"],
            "strain_or_isolate": isolate or meta["isolate"] or meta["strain"],
            "protein_accession": acc,
            "source_genome_accession": genome_acc,
            "genome_definition": genome_def,
            "country": country,
            "collection_date": date or meta["collection_date"],
            "collection_year": first_year(date or meta["collection_date"]),
            "host": host or meta["host"],
            "length": len(meta["sequence"]),
            "annotation_source": f"NCBI Protein {evidence}",
            "evidence_status": evidence + ("; core reference named in project brief" if meta["is_core"] == "True" else ""),
            "cds_location": cds_loc,
            "cds_gene": cds_gene,
            "cds_product": cds_prod,
            "translation_matches_protein": match,
            "verification": "; ".join(verification) or "ok",
            "selection_reason": sel["reason"],
            "protein_url": f"https://www.ncbi.nlm.nih.gov/protein/{acc}",
            "genome_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{genome_acc}" if genome_acc else "",
            "retrieval_date_utc": now,
            "sequence": meta["sequence"],
        })
        print(f"{manifest[-1]['seq_id']:<11} {acc:<15} genome={genome_acc:<12} match={match:<4} "
              f"{manifest[-1]['country'] or '-':<14} {manifest[-1]['collection_year'] or '-':<5} {manifest[-1]['verification']}")

    write_fasta(RAW / "selected_g_proteins.fasta",
                ((m["protein_accession"], f"{m['seq_id']} {m['organism_name']} {m['strain_or_isolate']}".strip(), m["sequence"])
                 for m in manifest))
    with (META / "master_manifest.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(manifest)
    print(f"\n{len(manifest)} sequences -> {META / 'master_manifest.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
