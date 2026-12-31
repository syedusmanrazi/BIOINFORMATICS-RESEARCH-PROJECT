# Phase 7 Audit - Structural Interface Analysis

**Date:** 2026-12-31 · **Verdict:** PASS with disclosed limits

## 1. Executed
- `scripts/download_structures.py`: 8 mmCIF files from RCSB (2VSM, 3D12, 2VSK, 6PDL, 6P7Y, 6P7S,
  4UF7, 6THG); sizes and SHA-256 in `structures/structure_files.csv`.
- `scripts/structure_utils.py`: own mmCIF parser, Smith-Waterman mapper, SciPy cKDTree distances,
  Shrake-Rupley SASA. Bio.PDB is blocked on this PC (see README), PyMOL is not used.
- `tests/test_structure_utils.py`: 8 unit tests, all pass (quoted CIF values, loops, hydrogen/water/
  extra-model exclusion, insertion codes, label_seq_id, min-distance, tag-tolerant mapping, SASA of an
  isolated atom). Written before the analysis code was run on real structures.
- `scripts/structural_analysis.py`, `scripts/fig_interface.py`.

## 2. Method (fixed before looking at conservation of contact positions)
Heavy atoms of ATOM records, model 1, primary alternate location. A viral residue is a contact if any
heavy atom is <= 4.5 A from any atom of its partner ephrin chain; 4.0 A and 5.5 A are sensitivity runs
on the same distances. Each G chain is paired with the ephrin chain it touches most (>= 20 atom pairs).
Relative SASA is computed on the viral chain alone (Tien 2013 maxima).

## 3. Mapping validation (three-way: PDB author number, full-length position, alignment column)
- Every construct maps to the curated full-length reference with local-alignment identity 1.000 and
  0 amino-acid mismatches between observed residues and the reference.
- Mapped position equals the SIFTS-derived offset for 100% of observed residues in all 8 structures.
- Mapped position equals the PDB author number for 99.1-100% of residues; the exceptions are 1-2
  residues in 2VSM/3D12 and 18 in 6THG that fall in unmapped construct regions (tags/linker). None of
  the unmapped residues is a contact (checked: 0 contact residues lack a position).
- Hand check: Nipah G residues in 2VSM within 4.5 A of ephrin-B2 include E501, W504, E505, Q530, E533,
  Y581, I588, Y389, F458 and E579, each with the expected amino acid at the mapped position. I recalled
  these from the literature on Nipah G-ephrin binding but did not re-read the papers here, so treat
  the match as consistent, not as independent validation.
- Caveat: 3D12 is an ephrin-B3 complex with chains as annotated by RCSB.

## 4. Results
- 62 viral/receptor chain pairs examined; every G chain has exactly one partner (413-529 atom pairs;
  4UF7 270-397 for 6THG). 683 contact residues across 20 G chain copies in 8 structures.
- Contacts per copy are 31-40, and the contact columns are similar across all viruses and both
  receptor classes (Fig. 4). Contact counts at 4.0/4.5/5.5 A: 33-147 / 33-181 / 38-240 per structure
  (6THG has five copies).
- Median relative SASA of contact residues 0.30 versus 0.14 for all observed residues: interface
  residues are more exposed on the unbound chain, as expected.
- Multiple copies in one entry are not independent; Phase 8 collapses them per structure.

## 5. Limitations and flags
- Several non-partner pairings carry many atom contacts (e.g. 4UF7 up to 198, 6PDL up to 153,
  6THG up to 124 pairs): these are crystal-packing or oligomer contacts and are excluded; I did not
  test whether any is biologically relevant.
- 6THG (4.07 A) is low resolution and is used only as a check; 2VSM (1.8 A) and 4UF7 (1.7 A) are best.
- Cedar and Ghana alignments rest on one sequence each. The interface residues of Langya and Mojiang
  have no structure; their positions are inferred by homology only and are labelled that way.
- Contact does not equal energetic importance; no energetics or mutagenesis were analysed.

## 6. Files
`results/tables/{structure_mapping_qc,interface_pairs,interface_residues_all,interface_contacts_4.5A,column_interface_map}.csv`,
`results/figures/fig04_interface_map.(png|pdf)`.
