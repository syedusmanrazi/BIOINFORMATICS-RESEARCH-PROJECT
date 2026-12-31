# Phase 3 Audit - Sequence Quality Control

**Date:** 2026-12-31 · **Verdict:** PASS

## 1. Executed

`scripts/qc_sequences.py` on the 20-sequence master manifest. Checks: duplicate accession,
identical sequence, length vs species median and 540-700 window, ambiguous residues,
Met start, internal stops, non-standard characters, organism-name consistency, CDS
translation match, CDS product looks like G, missing country/year, and an alignment-based
nearest-neighbour species check (MAFFT 7.526, `--auto`).

## 2. Results

- 20 in, **17 curated** (Nipah 5, Hendra 4, Cedar 2, Ghana 1, Langya 3, Mojiang 2).
- **3 excluded, all exact duplicates**, each represented by a retained record:
  Cedar_03 (RefSeq YP_009094086.1) = Cedar_01; Ghana_02 (RefSeq YP_009091838.1) = Ghana_01;
  Mojiang_03 (RefSeq YP_009094095.1) = Mojiang_01. The GenBank record was retained because
  the brief names those genome accessions; the RefSeq copy is listed in `qc_exclusions.csv`.
- 0 ambiguous residues, 0 internal stops, 0 non-standard characters, 0 length outliers in
  the curated set; all 17 start with Met.
- Soft flags: Nipah_01 (AF212302) and Hendra_01 (AF017149) have no country or year in GenBank.
- Every sequence's nearest neighbour belongs to its own species; within-species nearest
  distances 0.5-3.2% (Nipah 1.2-1.5%, Hendra 0.5-0.7%, Langya 1.3-3.2%, Mojiang 6.7%).

## 3. Honest notes

- The "26% divergent" Nipah isolate flagged in Phase 2 was an artefact of masked residues,
  not biology; it exposed a selection-rule flaw that is now corrected (see Phase 2 audit §7).
- The sample was chosen to maximise within-species divergence, so within-species
  conservation here is, if anything, understated; the sample is not a random draw.
- Sequence identity of two sequences does not mean the viruses are the same isolate; the
  RefSeq entries are re-annotations of the same genomes.

## 4. Gaps

No statistical test of annotation correctness beyond alignment nearest-neighbour and CDS
translation checks. Signal-peptide / transmembrane prediction was not run (G is a type II
membrane protein; N-terminal cytoplasmic and TM regions will align poorly and are flagged
in Phase 4).

## 5. Integrity check

No sequence removed silently: 3 exclusions logged with reasons and representatives.
