"""Stage A.3 - select a non-redundant, accession-traceable G-protein set.

The 252 discovered candidates are heavily redundant (125 Nipah and 85 Hendra records, many
identical). Using them all would let two species dominate every statistic, so a documented,
deterministic selection rule is applied. EVERY candidate gets a row in
data/metadata/selection_log.csv saying whether it was selected and why not otherwise.

Rules
  1. Scope: organism maps to one of the six project groups (Nipah, Hendra, Cedar, Ghana,
     Langya, Mojiang). Other henipaviruses (Camp Hill, shrew viruses, ...) are recorded as
     'out of project scope', not discarded silently.
  2. Eligibility: not partial, 540-700 aa, no 'UNVERIFIED' flag, and at most 1% ambiguous
     residues (X, B, Z, J, U, O, *). Added after the first run showed that the
     farthest-point rule was choosing sequences with long runs of X (masked low-coverage
     sequence) because X was counted as a mismatch; see results/audits/phase_02_audit.md.
  3. Always selected: the four core G proteins named in the brief, and every eligible record
     of the small groups (Cedar, Ghana, Mojiang).
  4. Large groups (Nipah, Hendra, Langya): seed with the core / RefSeq record, then add the
     most divergent remaining sequences (farthest-point rule on MAFFT p-distance) up to a
     cap (Nipah 5, Hendra 4, Langya 3). This keeps lineage diversity, not just count.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

from fasta_io import read_fasta, write_fasta
from tools import run_mafft

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "data" / "metadata"
RAW = ROOT / "data" / "raw"
WORK = ROOT / "results" / "logs" / "selection_work"

CAPS = {"Nipah": 5, "Hendra": 4, "Langya": 3}
ALWAYS_ALL = {"Cedar", "Ghana", "Mojiang"}


def project_group(organism: str) -> str:
    o = organism.lower()
    for key, group in (("nipah", "Nipah"), ("hendra", "Hendra"), ("cedar", "Cedar"),
                       ("ghana", "Ghana"), ("langya", "Langya"), ("mojiang", "Mojiang")):
        if key in o:
            return group
    return "out_of_scope"


AMBIGUOUS = set("XBZJUO*")


def pdist(a: str, b: str) -> float:
    """Uncorrected p-distance over columns where neither sequence has a gap or an ambiguous residue."""
    pairs = [(x, y) for x, y in zip(a, b)
             if x != "-" and y != "-" and x not in AMBIGUOUS and y not in AMBIGUOUS]
    if not pairs:
        return 1.0
    return sum(x != y for x, y in pairs) / len(pairs)


def main() -> int:
    with (META / "candidates_metadata.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    for r in rows:
        r["group"] = project_group(r["organism"])
        r["n_ambiguous"] = sum(ch in AMBIGUOUS for ch in r["sequence"])
        r["eligible"] = (r["is_partial"] == "False" and 540 <= int(r["length"]) <= 700
                         and "UNVERIFIED" not in r["annotation_flags"]
                         and r["n_ambiguous"] <= 0.01 * int(r["length"]))
        r["selected"], r["reason"] = False, ""

    # Raw FASTA of every candidate, untouched, for provenance.
    RAW.mkdir(parents=True, exist_ok=True)
    write_fasta(RAW / "candidates_all.fasta",
                ((r["protein_accession"], f"{r['organism']} | {r['definition']}", r["sequence"])
                 for r in rows))

    pool = [r for r in rows if r["group"] != "out_of_scope" and r["eligible"]]
    WORK.mkdir(parents=True, exist_ok=True)
    pool_fa = WORK / "pool.fasta"
    write_fasta(pool_fa, ((r["protein_accession"], "", r["sequence"]) for r in pool))
    aln_fa = WORK / "pool_aligned.fasta"
    run_mafft(pool_fa, aln_fa, ["--auto", "--thread", "4", "--quiet"], WORK / "mafft.log")
    aligned = {i: s for i, _, s in read_fasta(aln_fa)}

    by_acc = {r["protein_accession"]: r for r in rows}
    for group in ("Nipah", "Hendra", "Cedar", "Ghana", "Langya", "Mojiang"):
        members = [r for r in pool if r["group"] == group]
        if group in ALWAYS_ALL:
            for r in members:
                r["selected"], r["reason"] = True, f"selected: all eligible {group} records retained"
            continue
        chosen = [r for r in members if r["is_core"] == "True"]
        if not chosen:
            refs = [r for r in members if r["is_refseq"] == "True"]
            chosen = refs[:1] or members[:1]
        for r in chosen:
            r["selected"], r["reason"] = True, "selected: core/RefSeq seed"
        while len(chosen) < CAPS[group]:
            rest = [r for r in members if not r["selected"]]
            if not rest:
                break
            # farthest point: maximise the minimum distance to anything already chosen
            scored = [(min(pdist(aligned[r["protein_accession"]], aligned[c["protein_accession"]])
                           for c in chosen), r) for r in rest]
            best_d, best = max(scored, key=lambda t: (t[0], t[1]["protein_accession"]))
            if best_d == 0.0:
                break  # everything remaining is identical to a chosen sequence
            best["selected"], best["reason"] = True, f"selected: most divergent remaining (min p-dist {best_d:.4f})"
            chosen.append(best)
        for r in members:
            if not r["selected"]:
                nearest = min(((pdist(aligned[r["protein_accession"]], aligned[c["protein_accession"]]), c)
                               for c in chosen), key=lambda t: t[0])
                r["reason"] = (f"not selected: redundant within {group} (cap {CAPS[group]}); "
                               f"p-dist {nearest[0]:.4f} to selected {nearest[1]['protein_accession']}")

    for r in rows:
        if r["group"] == "out_of_scope":
            r["reason"] = "not selected: organism outside the six project groups (recorded, not analysed)"
        elif not r["eligible"]:
            why = []
            if r["is_partial"] != "False": why.append("partial")
            if not 540 <= int(r["length"]) <= 700: why.append(f"length {r['length']} outside 540-700")
            if "UNVERIFIED" in r["annotation_flags"]: why.append("UNVERIFIED annotation")
            if r["n_ambiguous"] > 0.01 * int(r["length"]): why.append(f"{r['n_ambiguous']} ambiguous residues (>1%)")
            r["reason"] = "not selected: ineligible (" + ", ".join(why) + ")"

    out = META / "selection_log.csv"
    cols = ["protein_accession", "organism", "group", "definition", "length", "source_genome_accession",
            "is_core", "is_refseq", "n_ambiguous", "eligible", "selected", "reason"]
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    chosen_all = [r for r in rows if r["selected"]]
    print(f"candidates={len(rows)}  in project scope={sum(r['group'] != 'out_of_scope' for r in rows)}  "
          f"eligible in pool={len(pool)}  SELECTED={len(chosen_all)}")
    for g in ("Nipah", "Hendra", "Cedar", "Ghana", "Langya", "Mojiang"):
        print(f"  {g:<8} selected {sum(r['group'] == g for r in chosen_all)} of "
              f"{sum(r['group'] == g for r in rows)} candidates")
    print(f"-> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
