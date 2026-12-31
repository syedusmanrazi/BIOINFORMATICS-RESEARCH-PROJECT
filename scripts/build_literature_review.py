"""Build references/literature_review.csv.

Bibliographic fields (title, authors, year, journal, DOI) are copied programmatically from
Europe PMC records in references/curated_records.json, so they cannot be mistyped or
invented. The analytic fields (viruses, methods, datasets, findings, limitations,
relevance) are written by hand ONLY from what each paper's abstract states; where the
abstract is silent the cell says so rather than guessing. Full texts were not read.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REFS = ROOT / "references"
NS = "Not stated in abstract"

# doi -> (viruses, methods, datasets, main_findings, limitations_for_this_project, relevance)
NOTES: dict[str, tuple[str, str, str, str, str, str]] = {
    "10.1038/NSMB.1435": (
        "Nipah; Hendra",
        "X-ray crystallography of G-ephrin-B2 complexes",
        "PDB 2VSM (Nipah G + human ephrin-B2); 2VSK (Hendra G + human ephrin-B2)",
        "Both G proteins bind ephrin-B2 through an extensive protein-protein interface, including a phenylalanine of ephrin-B2 fitting a hydrophobic pocket on G.",
        "Structural description only; no evolutionary or conservation analysis across the genus.",
        "Primary source for 2VSM and the Hendra complex 2VSK; defines the experimental contact set for NiV-G.",
    ),
    "10.1073/pnas.0804797105": (
        "Nipah",
        "X-ray crystallography of NiV-G unbound and bound to ephrin-B3",
        "PDB 3D11 (unbound NiV-G); 3D12 (NiV-G + ephrin-B3)",
        "Complex formation buries a protruding ephrin loop in the central cavity of the G beta-propeller; explains specificity for ephrin-B2/B3 only.",
        "Single-virus structures; no cross-species conservation analysis.",
        "Primary source for 3D11 and 3D12. NOTE: per RCSB, 3D11 is the unbound G structure and 3D12 is the ephrin-B3 complex, so the brief's labelling of 3D11 as a complex is corrected here.",
    ),
    "10.1128/jvi.01344-08": (
        "Nipah",
        "X-ray crystallography (2.2 A, unbound NiV-G); mass spectrometry of glycans; structural conservation mapping across paramyxoviruses",
        "Unbound NiV-G structure; comparison with ephrin-B2-bound form",
        "Receptor binding involves conformational change, most pronounced in the 579-590 loop; also maps structural conservation and glycosylation sites from other paramyxoviruses.",
        "Conservation analysis is structural mapping across the family, not a quantitative contact vs non-contact comparison.",
        "Shows the receptor-binding loops are conformationally flexible; relevant to interpreting which residues are resolved and contacting.",
    ),
    "10.1073/pnas.1911773116": (
        "Cedar; Nipah; Hendra",
        "X-ray crystallography of CedV G alone and with ephrin-B1/B2; receptor usage assays",
        "PDB 6P72 (CedV G), 6P7S (+ephrin-B1), 6P7Y (+ephrin-B2)",
        "CedV G shares only ~30% identity with NiV/HeV G yet uses ephrin-B2; its receptor-binding site is structurally distinct, accommodating additional ephrins; species-specific ephrin-A1 use.",
        "Stresses structural distinctness of the binding site; no quantitative per-position conservation analysis.",
        "Primary source for 6P7Y, 6P7S, 6P72. Directly motivates the question of whether contact residues are conserved despite low overall identity.",
    ),
    "10.26508/lsa.201900578": (
        "Cedar; Hendra; Nipah",
        "X-ray crystallography of CedV G unbound and with ephrin-B1; entry assays",
        "PDB 6THB (CedV G), 6THG (CedV G + ephrin-B1)",
        "A key region of molecular specificity directs ephrin-B1 use while a universal mode of ephrin-B2 recognition is preserved.",
        "Sequence-level conservation not quantified; 6THG resolution is low (4.07 A per RCSB).",
        "Independent CedV G-ephrin-B1 structure that can be used as a robustness check against 6P7S.",
    ),
    "10.1371/journal.pone.0048742": (
        "Hendra",
        "X-ray crystallography of HeV-G alone and with ephrin-B2; structure-based mutagenesis of interface residues",
        "PDB 6PD4 (HeV G), 6PDL (HeV G + ephrin-B2)",
        "Ephrin-B2/B3 Trp122 acts as a latch; mutagenesis shows interface residues matter for attachment and entry; complex stability does not strongly track entry efficiency.",
        "Does not extend to evolutionary comparison.",
        "Primary source for 6PDL. Note PDB 6PDL was deposited 2019 although the paper is 2012.",
    ),
    "10.1038/s41467-017-00863-3": (
        "Nipah",
        "Second harmonic generation, hydrogen/deuterium exchange, electron microscopy",
        "NiV-G with monomeric and dimeric ephrin-B2",
        "Monomeric and dimeric receptors induce distinct allosteric changes in G, including in the stalk.",
        "Conformational dynamics study; no sequence analysis.",
        "Context for the limits of a static contact definition.",
    ),
    "10.1128/jvi.01838-23": (
        "Nipah; Ghana",
        "Structure-informed chimeras and point mutations between GhV and NiV receptor-binding proteins; pseudovirus entry assays",
        "NiV-G/GhV-G chimeras (not a public sequence dataset)",
        "Identifies two NiV regions and point changes (N557S, Y581T) that impair ephrin-B3 binding; identifies regions limiting GhV ephrin-B2 binding.",
        "Mutational effects are phenotypes of engineered constructs, not natural-variation conservation.",
        "Experimental evidence that specific interface positions determine receptor usage; useful to interpret variable contact positions without inferring specificity from sequence alone.",
    ),
    "10.1128/jvi.00621-23": (
        "Nipah; other henipaviruses",
        "Sequence-basis analysis of ephrin-B2 selectivity and engineering of a soluble decoy receptor (specific techniques not stated in abstract)",
        NS,
        "Defines sequence basis of ephrin-B2 selectivity for NiV G and uses it to engineer a decoy receptor.",
        "Focuses on host ligand sequence, not on the viral G sequence.",
        "Host-side complement to this viral-side study.",
    ),
    "10.1073/pnas.1501690112": (
        "Ghana; Nipah; Hendra",
        "X-ray crystallography of GhV-G with ephrin-B2; functional assays",
        "PDB 4UF7 (GhV-G + human ephrin-B2, 1.7 A per RCSB)",
        "GhV-G (<30% identity to NiV/HeV G) binds ephrin-B2 via a surprisingly conserved mode, interpreted as ongoing evolutionary constraint; no ephrin-B3 binding detected; secondary interaction site distinguishes NiV-G.",
        "Qualitative structural comparison of a few complexes; no genus-wide per-position statistics reported in the abstract.",
        "CLOSEST PRIOR ART to this project's primary question. Frames conservation of the ephrin-B2 binding mode as a structural observation; this study adds an accession-traceable, quantitative, reproducible contact vs non-contact comparison. Also supplies 4UF7, a fourth virus (Ghana) for the structural set.",
    ),
    "10.1038/s41467-024-45202-5": (
        "Langya; Hendra; Nipah",
        "Cryo-EM of near full-length LayV-G; binding assays",
        "LayV-G cryo-EM structure",
        "LayV-G does not bind ephrin-B2/B3 and is antigenically distinct from HeV-G/NiV-G.",
        "No receptor complex exists for Langya.",
        "Reason Langya G cannot contribute experimental contact residues and, if sequenced, should be treated as a divergent outgroup rather than an ephrin-binding member.",
    ),
    "10.1016/j.str.2024.05.003": (
        "Langya; Mojiang; Nipah; Hendra; Cedar",
        "X-ray crystallography of LayV G C-terminal domain (2.77 A); surface plasmon resonance",
        "LayV G CTD structure",
        "LayV G resembles Mojiang G but differs markedly from NiV/HeV/CedV G; SPR shows no ephrin-B binding.",
        "No ephrin complex.",
        "Supports grouping Langya and Mojiang G as a structurally distinct, non-ephrin-binding lineage.",
    ),
    "10.3390/v13030517": (
        "Mojiang; Ghana",
        "Fusion and receptor-tropism assays with recombinant MojV F and G; survey of A- and B-class ephrins",
        NS,
        "No A- or B-class ephrin serves as a primary MojV receptor; MojV F fuses better when paired with GhV G.",
        "MojV known only from sequence; receptor unknown.",
        "Justifies treating Mojiang G as lacking a known ephrin-contact set.",
    ),
    "10.3390/v11090800": (
        "Ghana; Nipah",
        "Truncated and chimeric GhV G constructs; surface expression and fusion assays",
        NS,
        "GhV G uses ephrin-B2; its cytoplasmic tail modulates GhV F fusogenicity and species-restricted fusion.",
        "Concerns cytoplasmic-domain function, not the receptor interface.",
        "Background on GhV G; supports excluding the cytoplasmic tail from interface comparisons.",
    ),
    "10.1128/jvi.00317-10": (
        "Hendra; Nipah",
        "X-ray crystallography of unliganded HeV-G beta-propeller; glycosylation-site analysis",
        "Unliganded HeV-G structure",
        "Ephrin-binding loops (Glu579-Pro590, Lys236-Ala245) are plastic before receptor engagement; proposes conserved dimer assembly.",
        "Structural; no conservation quantification.",
        "Supports expecting unresolved or shifted residues in loop regions during residue mapping.",
    ),
    "10.3201/eid3103.241134": (
        "Henipaviruses broadly",
        "Analysis of NCBI Virus and VIRION databases (~1,117 sequences, 142 complete genomes); phylogenetic dating",
        "NCBI Virus; VIRION",
        "Bat-borne and rodent/shrew-derived henipaviruses diverged ~11,000 years ago; documents host and geographic diversity.",
        "Genome-level diversity and dating; not a receptor-interface analysis.",
        "Context for sampling limitations and for using NCBI Virus as a data source.",
    ),
    "10.1128/jvi.00921-22": (
        "Angavokely; Hendra; Nipah; Cedar; Ghana; Mojiang; Gamak; Daeryong",
        "Genome characterisation of a virus from bat urine; phylogenetics; predictive structure-based alignments",
        "Angavokely virus genome",
        "AngV is a divergent bat henipavirus predicted unlikely to bind ephrin receptors.",
        "Prediction, not experiment.",
        "Shows that ephrin usage cannot be assumed across the genus.",
    ),
    "10.3390/v17040573": (
        "Cedar",
        "Pseudovirus and recombinant virus entry assays in Egyptian fruit bat cells",
        NS,
        "Bat ephrin-B1 and B2 mediate CedV entry; ephrin-A5 weakly; bat ephrin-A2 does not.",
        "Cell-culture entry; no sequence-structure analysis.",
        "Illustrates host-species dependence of receptor use.",
    ),
    "10.1111/1348-0421.13098": (
        "Nipah",
        "Sequence mutation survey; molecular docking; molecular dynamics",
        "Nipah G and F sequences (database not stated in abstract)",
        "Reports G mutations (e.g. Y228H) predicted by docking and MD to affect ephrin-B2 binding.",
        "Computational prediction; abstract gives no experimental validation.",
        "Existing bioinformatic work on Nipah G variation; differs from this study by being single-virus and docking-based.",
    ),
    "10.1080/21505594.2023.2273684": (
        "Nipah; Hendra; Langya; Gamak; Mojiang; Cedar",
        "Review",
        "Review of published data",
        "Summarises pathogenesis, genomics, epidemiology and host response across henipaviruses.",
        "Secondary source.",
        "Background; cited as a review, not as primary evidence.",
    ),
    "10.1056/NEJMc2202705": (
        "Langya",
        "Not stated in abstract (no abstract available in Europe PMC)",
        NS,
        "Reports a zoonotic henipavirus in febrile patients in China (from the title).",
        "Abstract not available; contents not assessed.",
        "Source for Langya virus identity; its sequence accessions must be verified directly in NCBI, not from this paper.",
    ),
}


def main() -> int:
    records = json.loads((REFS / "curated_records.json").read_text(encoding="utf-8"))
    out = REFS / "literature_review.csv"
    fields = ["title", "authors", "year", "doi", "journal", "viruses_investigated", "methods",
              "datasets", "main_findings", "limitations", "relevance_to_project",
              "evidence_basis"]
    missing = [d for d in NOTES if d not in records]
    if missing:
        raise SystemExit(f"No Europe PMC record for: {missing}")
    rows = []
    for doi, (viruses, methods, datasets, findings, limits, relevance) in NOTES.items():
        rec = records[doi]
        journal = (rec.get("journalInfo", {}) or {}).get("journal", {}).get("title", "")
        basis = "Abstract only (full text not read)" if rec.get("abstractText") else \
            "Title only (no abstract available)"
        rows.append({
            "title": (rec.get("title") or "").rstrip("."),
            "authors": rec.get("authorString", ""),
            "year": rec.get("pubYear", ""),
            "doi": rec.get("doi", doi),
            "journal": journal,
            "viruses_investigated": viruses,
            "methods": methods,
            "datasets": datasets,
            "main_findings": findings,
            "limitations": limits,
            "relevance_to_project": relevance,
            "evidence_basis": basis,
        })
    rows.sort(key=lambda r: (r["year"], r["title"]))
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} papers -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
