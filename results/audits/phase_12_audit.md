# Phase 12 Audit - Final QC and release readiness

**Date:** 2026-12-31 · **Verdict:** project complete locally; publication pending the owner's go-ahead

The complete itemised status is in `final_qc_checklist.md`. Summary: all analysis phases, figures, dashboard,
report, poster and notebooks are complete and tested; the gaps are listed as PARTIAL / NOT DONE there
(no selection analysis, no GitHub publication, untested environment.yml, no clean-room tool download,
literature from abstracts only, poster not print-proofed).

## Integrity-rule review
1. No invented data: all sequences, structures and references trace to NCBI, RCSB, Europe PMC or Crossref records.
2. No unexecuted analysis claimed: every statistic in the report is generated from `results/tables`.
3. No silent exclusions: three logged. Two structures from the brief were corrected or excluded with reasons (Phase 1).
4. Experimental vs inferred kept apart: contact columns come only from structures; Langya/Mojiang are labelled inference-only.
5. No inference of infectivity or specificity; no selection claim; novelty not claimed.
6. Provenance recorded (accessions, dates, tool versions and parameters, seeds, checksums).
Post hoc choices disclosed: the ambiguity eligibility rule; the "exposed non-contact" control was designated secondary.
