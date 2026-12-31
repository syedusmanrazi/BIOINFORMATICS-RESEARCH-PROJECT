# Phase 4 Audit - Multiple Sequence Alignment

**Date:** 2026-12-31 · **Verdict:** PASS, with known poorly aligned termini

## 1. Executed
`scripts/align_g.py`: MAFFT v7.526 L-INS-i (`--localpair --maxiterate 1000`) on the 17
curated G proteins (primary), plus `--auto` (sensitivity). Only viral G proteins were
aligned; no ephrins are in the alignment.

## 2. Outputs
`data/curated/g_alignment.fasta`, `g_alignment_auto.fasta`; `results/tables/alignment_stats.csv`,
`pairwise_identity.csv`, `alignment_summary.md`; figures `fig02a_alignment_overview`,
`fig02b_sequence_logo` (PNG 300 dpi + PDF). The logo was viewed only as a file listing;
the overview was visually inspected.

## 3. Checks and results
- 17 sequences x 672 columns. After removing gaps, every sequence is identical to its curated
  input (script aborts otherwise).
- 581 gap-free columns (86.5%); 68 columns have >50% gaps; 46 columns identical across all 17.
- L-INS-i vs `--auto`: co-column agreement (Jaccard over aligned residue pairs) 0.998, so
  downstream results are unlikely to depend on this choice of MAFFT mode. This tests only
  two MAFFT settings, not alignment uncertainty in general.
- Mean pairwise identity (gap columns excluded): Nipah vs Hendra 78.5%; Nipah/Hendra vs
  Cedar 29-31%; vs Ghana 27-28%; vs Langya/Mojiang ~21%; Langya vs Mojiang 85.8%
  (consistent across independent records, e.g. the human isolate SDQD_H1801 vs Tongguan1
  85.9%). Nipah-Hendra and Cedar values agree in magnitude with figures stated in the
  literature abstracts I retrieved (Cedar ~30%, Ghana <30%); I did not check the
  Langya-Mojiang figure against the literature.
- Within-species identity: Nipah 96.6%, Hendra 94.9%, Cedar 99.7%, Langya 97.4%, Mojiang 93.3%.

## 4. Problems seen
- **Termini align poorly.** Nipah, Hendra, Langya and Mojiang begin at column 20-21; Cedar
  and Ghana begin at column 1 (longer N-terminal region before the transmembrane segment).
  Consensus frequency over columns 1-19 is ~0.1. A single Hendra residue sits near column
  672 far from its sequence core, aligned to the Ghana C-terminal tail: an alignment
  artefact. These columns carry gap fractions >50% and are excluded from conservation
  statistics in Phase 6 by a pre-stated rule.
- 49 internal gap characters in Hendra vs 28-30 in Nipah/Cedar reflect indels relative to
  the most divergent sequences (Ghana/Langya); not independently checked against structures.
- The logo weights each species by its number of sequences (Nipah 5, Ghana 1): it is a
  summary of this sample, not of henipavirus diversity.

## 5. Gaps
No TM/signal-peptide prediction. No alignment-uncertainty method (e.g. GUIDANCE) was run.

## 6. Integrity check
All figures are drawn from the alignment file. No data altered.
