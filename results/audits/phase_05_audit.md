# Phase 5 Audit - Phylogenetic Analysis

**Date:** 2026-12-31 · **Verdict:** PASS; deep relationships are weakly supported and are reported as such

## 1. Executed
`scripts/phylo_g.py` -> IQ-TREE multicore 2.4.0, seed 20261231, 4 threads, on the 17-sequence
L-INS-i alignment. Primary: ModelFinder (`-m MFP`, 1,232 protein models, BIC), 1000 UFBoot2
replicates + 1000 SH-aLRT. Sensitivity: (a) alignment trimmed to columns with <=50% gaps
(604 of 672), (b) full alignment fixed to LG+G4.

## 2. Results
- Best model by BIC: **FLU+G4** (BIC weight 0.88; gamma alpha 1.71). Log-likelihood -8286.19.
  Note AIC/AICc preferred FLU+F variants; the choice follows BIC as stated in the plan.
- 554 of 672 sites parsimony-informative; 86 constant sites.
- 14 internal branches, **7 well supported** (SH-aLRT >= 80 and UFBoot >= 95).
- Well supported: Nipah+Hendra clade (100/100); Cedar pair (100/100); Langya+Mojiang clade
  (100/100); Hendra and Nipah subclades (94-99 / 95-99 mostly).
- Weakly supported: the join of Ghana with the Langya+Mojiang group versus Cedar (**52/64**),
  Langya internal (68/63, 88/65), Mojiang pair (64/84), one Nipah split (31/68).
- **Topology identical (Robinson-Foulds 0)** between the primary tree, the trimmed-alignment
  tree and the LG+G4 tree. I independently recomputed RF = 0 from the Newick files.

## 3. Unexpected / noteworthy
- The Langya+Mojiang branch to the rest is ~3.1 substitutions/site and Cedar/Ghana branches
  are ~1.56. At this depth, with 20-30% pairwise identity, substitutions are likely
  saturated; long-branch artefacts are possible, and the relative order of Cedar, Ghana and
  the Langya/Mojiang group is **not resolved** by this single protein.
- Midpoint rooting is used only for drawing; it falls on the Langya/Mojiang branch and is not
  evidence about the ancestral root. No outgroup was sampled.
- Within-species splits (Nipah/Hendra) are shallow and several have low support, as expected
  for near-identical sequences.
- I did not compare this topology against published whole-genome henipavirus trees, so I make
  no statement about agreement with them.

## 4. Limitations
Single gene (G); 17 sequences chosen to maximise within-species divergence (not a random
sample); gene tree, not a species tree; no codon model or selection analysis.

## 5. Files
`results/trees/g_protein_ml.treefile` (Newick, SH-aLRT/UFBoot labels), `results/trees/{primary,trimmed,lg_g4}/`
(full IQ-TREE logs), `results/tables/phylogeny_summary.md`, `results/figures/fig01_ml_tree.(png|pdf)`.
