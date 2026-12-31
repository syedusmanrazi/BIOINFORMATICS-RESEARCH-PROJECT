"""Stage F - experimentally observed G-ephrin interface residues and their mapping.

For every complex in STRUCTURES:
  1. identify viral G chains and ephrin chains from the mmCIF entity descriptions;
  2. map each crystallised construct (SEQRES) onto the full-length curated G protein of that
     virus by local alignment (tags/truncations are left unmapped), then onto the alignment
     column; cross-check against the author residue numbers and the SIFTS offsets recorded
     from RCSB in structures/structure_validation.csv;
  3. pair each viral chain with the ephrin chain it touches most (>= 20 atom pairs within
     4.5 A); other pairings are reported as crystal contacts, not interface;
  4. for every observed viral residue record the minimum heavy-atom distance to its partner
     ephrin chain and its relative solvent accessibility on the viral chain alone.

Thresholds: 4.5 A (primary) and sensitivity 4.0 A and 5.5 A on the same distances.
Direct experimental observation is kept separate from homology mapping: a residue is only
'experimental' in a structure of that virus; the alignment column is shared with other
viruses by homology, which the column table labels explicitly.

Outputs (results/tables/)
  structure_mapping_qc.csv        construct-to-reference mapping quality, one row per structure
  interface_pairs.csv             atom-contact counts for every viral/ephrin chain pair
  interface_residues_all.csv      every observed viral residue in every interface copy
  interface_contacts_4.5A.csv     contacting residues only (the deliverable table)
  column_interface_map.csv        per alignment column x structure status
"""

from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd

from fasta_io import read_fasta
from msa_utils import read_alignment, ungapped_to_column
from structure_utils import (MAX_ASA, contact_distances, count_atom_contacts, local_align,
                             parse_mmcif, residue_sasa)

ROOT = Path(__file__).resolve().parents[1]
STRUCT_DIR = ROOT / "structures"
TABLES = ROOT / "results" / "tables"

STRUCTURES = [  # pdb, virus group, curated reference sequence, receptor
    ("2VSM", "Nipah", "Nipah_01", "ephrin-B2"),
    ("3D12", "Nipah", "Nipah_01", "ephrin-B3"),
    ("2VSK", "Hendra", "Hendra_01", "ephrin-B2"),
    ("6PDL", "Hendra", "Hendra_01", "ephrin-B2"),
    ("6P7Y", "Cedar", "Cedar_01", "ephrin-B2"),
    ("6P7S", "Cedar", "Cedar_01", "ephrin-B1"),
    ("4UF7", "Ghana", "Ghana_01", "ephrin-B2"),
    ("6THG", "Cedar", "Cedar_01", "ephrin-B1"),
]
PRIMARY, ALTERNATIVES = 4.5, (4.0, 5.5)
MIN_INTERFACE_ATOM_PAIRS = 20


def sifts_offsets(validation: pd.DataFrame, pdb: str) -> list[tuple[int, int, int]]:
    """(entity_beg, ref_beg, length) blocks for the viral entity of a PDB entry."""
    rows = validation[(validation.pdb_id == pdb) & validation.sifts_alignment.notna()]
    out = []
    for text in rows.sifts_alignment:
        for block in str(text).split(";"):
            try:
                acc, rest = block.split(":")
                beg, rest = rest.split("->")
                ref_beg, length = rest.rstrip(")").split("(")
                out.append((int(beg), int(ref_beg), int(length), acc))
            except ValueError:
                continue
    return out


def main() -> int:
    TABLES.mkdir(parents=True, exist_ok=True)
    ids, aligned = read_alignment(ROOT / "data" / "curated" / "g_alignment.fasta")
    aligned_by_id = dict(zip(ids, aligned))
    curated = {i: s for i, _, s in read_fasta(ROOT / "data" / "curated" / "g_proteins_curated.fasta")}
    validation = pd.read_csv(STRUCT_DIR / "structure_validation.csv")

    qc_rows, pair_rows, res_rows = [], [], []
    for pdb, virus, ref_id, receptor in STRUCTURES:
        st = parse_mmcif(STRUCT_DIR / f"{pdb}.cif")
        ref = curated[ref_id]
        col_of = ungapped_to_column(aligned_by_id[ref_id])
        receptor_chains = [c for c in st.residues if "ephrin" in st.entity_desc.get(st.chain_entity[c], "").lower()]
        viral_chains = [c for c in st.residues if c not in receptor_chains]

        # one mapping per viral entity (construct SEQRES -> reference)
        entity = st.chain_entity[viral_chains[0]]
        seqres = st.entity_seq[entity]
        pairs, score, ident = local_align(seqres, ref)
        sifts = [b for b in sifts_offsets(validation, pdb) if b[3] not in ("P52799", "P52795", "O35393", "P98172")]
        observed = [r for c in viral_chains for r in st.residues[c]]
        auth_match = sum(1 for r in observed if pairs.get(r.label_seq) == r.auth_seq) / len(observed)
        sifts_match, sifts_n = 0, 0
        for r in observed:
            for beg, ref_beg, length, _ in sifts:
                if beg <= r.label_seq < beg + length:
                    sifts_n += 1
                    sifts_match += (pairs.get(r.label_seq) == ref_beg + r.label_seq - beg)
        aa_mismatch = sum(1 for r in observed if r.label_seq in pairs and ref[pairs[r.label_seq] - 1] != r.aa)
        qc_rows.append({
            "pdb_id": pdb, "virus": virus, "reference_sequence": ref_id, "receptor": receptor,
            "viral_chains": ";".join(viral_chains), "receptor_chains": ";".join(receptor_chains),
            "construct_seqres_len": len(seqres), "mapped_construct_residues": len(pairs),
            "local_alignment_identity": round(ident, 4),
            "construct_range_on_reference": f"{min(pairs.values())}-{max(pairs.values())}",
            "observed_residues_all_viral_chains": len(observed),
            "observed_residues_unmapped": sum(1 for r in observed if r.label_seq not in pairs),
            "observed_residues_aa_differs_from_reference": aa_mismatch,
            "fraction_author_number_equals_mapped_position": round(auth_match, 4),
            "fraction_sifts_offset_equals_mapped_position": round(sifts_match / sifts_n, 4) if sifts_n else "",
        })

        # chain pairing by atom-contact counts at the primary cutoff
        partner: dict[str, str] = {}
        for vc in viral_chains:
            counts = {rc: count_atom_contacts(st, vc, rc, PRIMARY) for rc in receptor_chains}
            best = max(counts, key=counts.get)
            for rc, n in counts.items():
                pair_rows.append({"pdb_id": pdb, "viral_chain": vc, "receptor_chain": rc,
                                  "atom_pairs_within_4.5A": n,
                                  "classification": ("interface (partner)" if rc == best and n >= MIN_INTERFACE_ATOM_PAIRS
                                                     else "crystal contact / none")})
            if counts[best] >= MIN_INTERFACE_ATOM_PAIRS:
                partner[vc] = best

        for vc, rc in partner.items():
            dist = contact_distances(st, vc, rc)
            sasa = residue_sasa(st, vc)
            for ridx, r in enumerate(st.residues[vc]):
                pos = pairs.get(r.label_seq)
                d = dist[ridx]
                rsa = sasa[ridx] / MAX_ASA.get(r.aa, 200.0)
                res_rows.append({
                    "pdb_id": pdb, "virus": virus, "receptor": receptor, "viral_chain": vc, "receptor_chain": rc,
                    "pdb_residue_id": r.pdb_id, "aa": r.aa, "construct_index": r.label_seq,
                    "full_length_position": pos if pos else "",
                    "reference_aa": ref[pos - 1] if pos else "",
                    "alignment_column": col_of[pos] + 1 if pos else "",
                    "min_heavy_atom_distance_A": round(d, 3),
                    "relative_sasa_unbound_chain": round(rsa, 3),
                    "contact_4.0A": d <= 4.0, "contact_4.5A": d <= PRIMARY, "contact_5.5A": d <= 5.5,
                    "classification": ("direct experimental contact (<=4.5 A)" if d <= PRIMARY
                                       else "observed, no contact at 4.5 A"),
                })
        print(f"{pdb}: viral chains {viral_chains}, partners {partner}, local identity {ident:.3f}, "
              f"author==mapped {auth_match:.3f}, unmapped observed {qc_rows[-1]['observed_residues_unmapped']}")

    pd.DataFrame(qc_rows).to_csv(TABLES / "structure_mapping_qc.csv", index=False)
    pd.DataFrame(pair_rows).to_csv(TABLES / "interface_pairs.csv", index=False)
    res = pd.DataFrame(res_rows)
    res.to_csv(TABLES / "interface_residues_all.csv", index=False)
    res[res["contact_4.5A"]].to_csv(TABLES / "interface_contacts_4.5A.csv", index=False)

    # column-level map: one status per (alignment column, structure), union over copies
    mapped = res[res.alignment_column != ""].copy()
    mapped["alignment_column"] = mapped.alignment_column.astype(int)
    grp = mapped.groupby(["pdb_id", "virus", "receptor", "alignment_column"]).agg(
        copies_observed=("viral_chain", "nunique"),
        copies_contacting_4_5=("contact_4.5A", "sum"),
        min_distance_A=("min_heavy_atom_distance_A", "min"),
        contact_4_0=("contact_4.0A", "any"), contact_4_5=("contact_4.5A", "any"),
        contact_5_5=("contact_5.5A", "any"),
        median_rsa=("relative_sasa_unbound_chain", "median"),
        full_length_position=("full_length_position", "first"), aa=("aa", "first"),
    ).reset_index()
    grp["evidence"] = "direct experimental observation in this structure"
    grp.to_csv(TABLES / "column_interface_map.csv", index=False)

    print(f"\nrows: pairs={len(pair_rows)} residues={len(res)} contacts@4.5={int(res['contact_4.5A'].sum())} "
          f"column-structure rows={len(grp)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
