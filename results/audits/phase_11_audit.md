# Phase 11 Audit - Report, poster, notebooks, README

**Date:** 2026-12-31 · **Verdict:** PASS with disclosed gaps

## Executed
- `scripts/verify_tool_references.py`: 12 methods references checked against Crossref (all resolved; title, journal,
  authors match what is cited). `references/tool_references_verified.csv`.
- `scripts/build_report.py` -> `report/report.html` + `report/report.pdf` (Edge headless): **10 pages**, 24 references
  (12 from the Europe PMC literature table, 12 verified methods papers). All numbers in the text come from the result tables.
- `scripts/build_poster.py` -> `poster/poster.pdf`: one A1 page (594 x 841 mm).
- `scripts/make_notebooks.py`: notebooks 01-07 written and **executed** (nbclient with the venv ipykernel). They
  assert that stored results are reproduced: all proteins match their genome CDS, the alignment reproduces the
  input sequences, entropy is recomputed identically, SIFTS mapping is 100%, the primary test is re-run with the
  stored seed (diff -0.101, p = 0.1664, matches).
- README.md, LICENSE (MIT; holder Syed Usman Razi), environment.yml (untested).

## Checks and corrections
- I read the report PDF in the browser pane (pages 1, 3, 5 and others at low zoom); layout is intact.
- Removed claims I could not support: "highly lethal / non-pathogenic" wording, "six-bladed", an unverified statement that
  the contact footprint lies on variable propeller loops, and a misstatement that 7 of 8 structures were of four viruses (all 8 are).
- Fixed a stale count of copies (20, not 22) in the Phase 7 audit and a 21-vs-20 secondary-analysis count in Phase 8.
- Reordered Results so figures appear in numeric order except Fig 2a, 3 after 1 (acceptable), and 6 last.
- The Nipah contact residues named in the report are labelled as recalled from the literature, not re-checked against the papers.

## Gaps
- The report's the paper has not been peer reviewed; the literature review rests on abstracts only
  and one database (Europe PMC).
- Figures contain their own titles in addition to captions (redundant, not wrong).
- The poster is 1 page and legible at A1 in a PDF viewer; it has not been printed or proofed at size.
- A DOCX version of the report was not produced (no python-docx / pandoc).
- Notebooks do not re-run MAFFT, IQ-TREE or NCBI retrieval; those are script-level steps.
