# Phase 6 Audit - Conservation and Entropy

**Date:** 2026-12-31 · **Verdict:** PASS

## 1. Executed
`scripts/conservation_g.py` on the 17-sequence L-INS-i alignment.

## 2. Definitions (written before any structural data were examined)
Gaps are not residues: frequencies use residues only and gap frequency is reported separately.
Shannon entropy H = -sum(p_i log2 p_i). Analysis columns require gap frequency <= 0.5
(604 of 672 columns, 89.9%). Two weightings: unweighted, and species-weighted (each virus
group contributes total weight 1). The species-weighted values are designated primary, because
sample sizes (Nipah 5 ... Ghana 1) reflect sequencing effort, not biology. This choice, and the
50% gap rule, were fixed before the contact positions were known.
The curated alignment contains no ambiguous residues (the script aborts if any appear).

## 3. Results
- Mean entropy 1.30 bits (unweighted) / 1.46 bits (species-weighted); median 1.45 / 1.57.
- Mean dominant-residue frequency 0.60 / 0.52. 52 columns carry a single residue type.
- Note: with only six species, species-weighted entropy cannot exceed log2(6) = 2.58 bits,
  so values are not comparable with entropies from large alignments.
- Heatmap (Fig. 6): Hendra is 60-100% identical to Nipah_01 per window with dips around columns
  250, 350-380 and 470; Cedar, Ghana, Langya and Mojiang are mostly <40% with scattered windows
  at 40-60%; blocks that are conserved across all lineages are visible near columns 140, 400
  and 610-620 (visual reading of the figure only, not tested).

## 4. Caveats
- Low entropy here means little variation among 17 sampled sequences, not proof of function.
- Conservation measured on 6 virus groups, one of which (Ghana) has a single sequence.
- No sequence-weighting scheme beyond species weights; no phylogenetic correction.

## 5. Files
`results/tables/per_position_conservation.csv` (includes residue numbers of Nipah_01, Hendra_01,
Cedar_01, Ghana_01 per column), `conservation_summary.md`; figures `fig03_conservation_profile`,
`fig06_conservation_heatmap`. Sequence logo: Phase 4 `fig02b`.
