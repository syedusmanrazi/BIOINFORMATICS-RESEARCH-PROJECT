"""Stage B - sequence quality control (reusable).

Reads the master manifest and applies explicit checks; nothing is dropped silently.

Checks (each recorded per sequence in data/metadata/qc_report.csv)
  duplicate accession        same protein accession twice
  identical sequence         exact amino-acid identity to an earlier-priority record
  length                     >10% from the species median, or outside 540-700 aa
  ambiguous residues         count of X/B/Z/J/U/O and '*'
  start / stop               begins with Met; no internal stop codon
  non-standard characters    anything outside the 20 amino acids + ambiguity codes
  metadata consistency       organism name matches the species label; CDS translation
                             matches the protein record; CDS gene/product looks like G
  nearest neighbour species  alignment-based: the most similar *other* sequence should
                             belong to the same species (flags possible misannotation),
                             except where the species has a single member

Exclusion rule: only an exact duplicate (identical sequence) or a failed hard check
(translation mismatch, internal stop, non-G product) removes a sequence from the curated
set; the removed record is written to qc_exclusions.csv with its reason and the retained
record that represents it. Soft flags (ambiguity, missing metadata) never exclude.

Usage:  python scripts/qc_sequences.py
"""

from __future__ import annotations

import csv
import statistics
from pathlib import Path

from fasta_io import read_fasta, write_fasta
from tools import run_mafft

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "data" / "metadata"
CURATED = ROOT / "data" / "curated"
WORK = ROOT / "results" / "logs" / "qc_work"

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS = set("XBZJUO")
ORGANISM_KEYS = {"Nipah": "nipah", "Hendra": "hendra", "Cedar": "cedar", "Ghana": "ghana",
                 "Langya": "langya", "Mojiang": "mojiang"}


def pdist(a: str, b: str) -> tuple[float, int]:
    """p-distance over columns where both residues are standard amino acids; returns (d, n)."""
    pairs = [(x, y) for x, y in zip(a, b) if x in STANDARD and y in STANDARD]
    if not pairs:
        return 1.0, 0
    return sum(x != y for x, y in pairs) / len(pairs), len(pairs)


def main() -> int:
    with (META / "master_manifest.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    CURATED.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)

    # --- alignment used only for the nearest-neighbour check ---
    write_fasta(WORK / "qc_input.fasta", ((r["seq_id"], "", r["sequence"]) for r in rows))
    run_mafft(WORK / "qc_input.fasta", WORK / "qc_aligned.fasta", ["--auto", "--quiet"], WORK / "mafft.log")
    aligned = {i: s for i, _, s in read_fasta(WORK / "qc_aligned.fasta")}
    species_of = {r["seq_id"]: r["species"] for r in rows}

    medians = {sp: statistics.median(int(r["length"]) for r in rows if r["species"] == sp)
               for sp in {r["species"] for r in rows}}
    seen_acc: dict[str, str] = {}
    # priority for keeping one of several identical sequences: core reference, then manifest order
    priority = sorted(rows, key=lambda r: (r["evidence_status"].find("core reference") < 0, rows.index(r)))
    first_with_seq: dict[str, str] = {}
    for r in priority:
        first_with_seq.setdefault(r["sequence"], r["seq_id"])

    report, exclusions = [], []
    for r in rows:
        seq, sid = r["sequence"], r["seq_id"]
        flags, hard = [], []

        if r["protein_accession"] in seen_acc:
            hard.append(f"duplicate accession (also {seen_acc[r['protein_accession']]})")
        seen_acc[r["protein_accession"]] = sid

        keeper = first_with_seq[seq]
        identical_to = keeper if keeper != sid else ""
        if identical_to:
            hard.append(f"identical sequence to {identical_to}")

        n_amb = sum(c in AMBIGUOUS for c in seq) + seq.count("*")
        length = len(seq)
        if n_amb:
            flags.append(f"{n_amb} ambiguous residue(s)")
        if abs(length - medians[r["species"]]) > 0.10 * medians[r["species"]] or not 540 <= length <= 700:
            flags.append(f"length {length} vs species median {medians[r['species']]:.0f}")
        if not seq.startswith("M"):
            flags.append("does not start with Met")
        if "*" in seq[:-1]:
            hard.append("internal stop codon")
        odd = sorted({c for c in seq if c not in STANDARD | AMBIGUOUS | {"*"}})
        if odd:
            hard.append(f"non-standard characters {odd}")

        if ORGANISM_KEYS[r["species"]] not in r["organism_name"].lower() and r["species"] not in ("Ghana",):
            flags.append(f"organism name '{r['organism_name']}' does not contain '{r['species']}'")
        if r["translation_matches_protein"] != "yes":
            hard.append(f"CDS translation check = {r['translation_matches_protein']}")
        if r["verification"] != "ok":
            hard.append(f"manifest verification: {r['verification']}")
        for field in ("country", "collection_year"):
            if not r[field]:
                flags.append(f"missing {field}")

        others = [o for o in rows if o["seq_id"] != sid]
        nn_sid, nn_d, nn_n = min(((o["seq_id"], *pdist(aligned[sid], aligned[o["seq_id"]])) for o in others),
                                 key=lambda t: (t[1], t[0]))
        same_species_members = sum(1 for o in others if o["species"] == r["species"])
        if same_species_members and species_of[nn_sid] != r["species"]:
            flags.append(f"nearest neighbour {nn_sid} is {species_of[nn_sid]}, not {r['species']}")

        status = "EXCLUDED" if hard else ("RETAINED_WITH_FLAGS" if flags else "RETAINED")
        report.append({
            "seq_id": sid, "species": r["species"], "protein_accession": r["protein_accession"],
            "source_genome_accession": r["source_genome_accession"], "length": length,
            "n_ambiguous": n_amb, "identical_to": identical_to, "nearest_neighbour": nn_sid,
            "nearest_neighbour_p_distance": f"{nn_d:.4f}", "nn_comparable_sites": nn_n,
            "soft_flags": "; ".join(flags), "hard_failures": "; ".join(hard), "status": status,
        })
        if hard:
            exclusions.append({"seq_id": sid, "protein_accession": r["protein_accession"],
                               "species": r["species"], "reason": "; ".join(hard),
                               "represented_by": identical_to,
                               "data_still_in": "data/metadata/master_manifest.csv; data/raw/"})

    kept = [r for r in rows if not any(x["seq_id"] == r["seq_id"] for x in exclusions)]
    write_fasta(CURATED / "g_proteins_curated.fasta",
                ((r["seq_id"], f"{r['protein_accession']} {r['organism_name']} {r['strain_or_isolate']}".strip(),
                  r["sequence"]) for r in kept))

    def dump(path: Path, data: list[dict], cols: list[str]) -> None:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=cols)
            writer.writeheader()
            writer.writerows(data)

    dump(META / "qc_report.csv", report, list(report[0].keys()))
    dump(META / "qc_exclusions.csv", exclusions,
         ["seq_id", "protein_accession", "species", "reason", "represented_by", "data_still_in"])

    counts = {s: sum(r["status"] == s for r in report) for s in ("RETAINED", "RETAINED_WITH_FLAGS", "EXCLUDED")}
    lines = [
        "# Sequence QC summary", "",
        f"Input: {len(rows)} verified sequences from data/metadata/master_manifest.csv.",
        f"Retained clean: {counts['RETAINED']}; retained with soft flags: {counts['RETAINED_WITH_FLAGS']}; "
        f"excluded: {counts['EXCLUDED']} -> curated set of {len(kept)}.", "",
        "## Exclusions", ""]
    lines += [f"- **{e['seq_id']}** ({e['protein_accession']}): {e['reason']}" for e in exclusions] or ["- none"]
    lines += ["", "## Soft flags (retained)", ""]
    lines += [f"- **{r['seq_id']}**: {r['soft_flags']}" for r in report if r["soft_flags"] and r["status"] != "EXCLUDED"] or ["- none"]
    lines += ["", "## Curated set by species", ""]
    for sp in ORGANISM_KEYS:
        lines.append(f"- {sp}: {sum(1 for r in kept if r['species'] == sp)}")
    (META / "qc_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
