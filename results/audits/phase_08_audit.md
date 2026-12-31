# Phase 8 Audit - Statistics: contact vs non-contact conservation

**Date:** 2026-12-31 · **Verdict:** PASS. The result is a weak/negative finding and is reported as one.

## 1. Executed
`scripts/stats_g.py` (seed 20261231). The primary analysis was written into the script docstring before it
was run: species-weighted entropy, union of contact columns from the 8 structures at 4.5 A against all
other analysis columns, circular-shift permutation (exact, 672 shifts, one-sided), and a 10-column block
bootstrap (5000 resamples) for the 95% CI. Everything else is labelled secondary and is not
multiplicity-adjusted. I had already seen Fig. 4 (where the contact columns are) but not their entropy.

## 2. Primary result
51 contact columns vs 553 other analysis columns: mean entropy 1.372 vs 1.473 bits, difference **-0.101 bits**
(95% block-bootstrap CI -0.275 to +0.060), permutation **p = 0.166**. Direction favours conservation of the
contact columns, but the data do not distinguish this from no difference. The primary hypothesis is **not
supported at conventional significance**.

## 3. Secondary / sensitivity (20 secondary analyses plus the primary = 21 rows; unadjusted)
- Every one of the 21 differences (primary included) is negative (contact columns lower entropy): -0.02 to -0.36 bits.
- Only two reach p < 0.05: contact vs *exposed* non-contact columns (-0.364 bits, p = 0.015, n = 51 vs 170)
  and the 5.5 A cutoff (-0.175, p = 0.036). With 20 secondary tests, about one nominal hit is expected by chance, so
  treat them as hypothesis-generating. The exposed-surface comparison is also post hoc as a control choice
  (I defined it as a control, but I did not pre-specify that it would be the one that matters).
- Head-domain control (-0.089, p = 0.28), per virus (-0.03 to -0.13; p 0.11-0.44), per receptor, dominant
  frequency, unweighted entropy, 4.0 A cutoff, MAFFT --auto alignment (-0.099, p = 0.17) and leave-one-
  virus-out (-0.04 to -0.15) are consistent with the primary and non-significant.
- A naive free label shuffle gives p = 0.14; it is shown for comparison only because it ignores the
  autocorrelation of neighbouring columns.

## 4. Interpretation and limits
- Plain reading: contact residues are, if anything, slightly less variable than other columns, and clearly
  less variable than other surface-exposed columns, but at this sample size the overall enrichment is not
  established. Contact columns include variable ones (entropy up to 2.2 bits) as well as invariant ones.
- Power is low: 6 virus groups bound entropy at log2(6) = 2.58 bits and many columns sit at the same few
  discrete values (stripes in Fig. 5A); columns are autocorrelated and the lineages are related; the set was
  chosen to maximise divergence; Ghana has one sequence.
- The contact set comes from 8 structures of 4 viruses; Langya and Mojiang are only in the conservation
  measure. No selection, specificity or infectivity inference is made. Conservation here is descriptive.
- Per-virus tests reuse the same six-lineage entropy, so they are not independent of each other.

## 5. Files
`results/tables/contact_vs_noncontact_stats.csv`, `results/figures/fig05_contact_vs_noncontact.(png|pdf)`.
