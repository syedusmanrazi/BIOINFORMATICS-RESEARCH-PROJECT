# Final QC completion checklist

Status key: **DONE** (executed and checked), **PARTIAL** (done with a stated gap), **NOT DONE**.
Evidence is in the file named; nothing here is claimed without an artefact.

## Science and data
| Item | Status | Evidence / gap |
|---|---|---|
| G proteins retrieved with provenance (accession, source genome, date) | DONE | `data/metadata/master_manifest.csv`; every protein matches its genome CDS translation |
| Sequence QC with logged exclusions | DONE | `qc_exclusions.csv` (3 identical RefSeq copies) |
| Selection rule documented | PARTIAL | Ambiguity eligibility rule added post hoc after inspecting a first selection (Phase 2 audit §7) |
| MAFFT alignment + sensitivity run | DONE | `g_alignment.fasta`, `--auto` agrees 0.998 |
| IQ-TREE 2 phylogeny with UFBoot2 + SH-aLRT | DONE | 7/14 branches well supported; deep order unresolved |
| Conservation / entropy per position | DONE | `per_position_conservation.csv` |
| Experimental interface residues from structures, mapped three ways | DONE | 8 complexes; SIFTS agreement 100%; 8 unit tests |
| Statistics respecting column non-independence | DONE | circular-shift permutation + block bootstrap; primary NOT significant |
| Selection analysis (dN/dS, site models) | NOT DONE | Deliberately outside scope; no selection claims are made |
| PyMOL | NOT DONE | Replaced by own parser + SciPy (approved substitution) |
| Literature review and novelty search | PARTIAL | 21 papers from Europe PMC abstracts; PubMed/Google Scholar not queried; full texts not read; novelty not claimed |

## Deliverables
| Item | Status | Evidence / gap |
|---|---|---|
| >= 6 publication-quality figures | DONE | 7 panels, 300 dpi PNG + PDF, captions file |
| Streamlit dashboard | DONE | AppTest passes for all 7 pages; Overview and Structures viewed in a browser. Local only; no deployment |
| Report 8-12 pages with real references | PARTIAL | 10 pages; 24 references (12 verified in Crossref, 12 from Europe PMC); not peer reviewed; no DOCX |
| Scientific poster | PARTIAL | One A1 PDF, viewed on screen; not proofed at print size |
| Notebooks 01-07 | DONE | executed; assertions reproduce stored results (heavy steps stay script-level) |
| README, LICENSE, environment.yml, requirements | PARTIAL | `environment.yml` built and tested on Linux/WSL2 (conda 26.11.0, Python 3.15.3; 9 tests pass, primary result reproduced), not on Windows (Smart App Control blocks conda; not bypassed); LICENSE holder Syed Usman Razi |
| Per-phase audits | DONE | `results/audits/phase_00..12`, this file |
| GitHub-ready repository | PARTIAL | `git init` done; **nothing committed, no remote, nothing pushed** |

## Verification run at the end
- `python -m unittest discover -s tests`: 9 tests, all pass (structure code x8, dashboard smoke test x1).
- `compileall` on scripts/, tests/, dashboard/: clean. No `shell=True`, `eval`, `exec`, `pickle` or `verify=False`.
- Tool archives re-hashed: MAFFT and IQ-TREE zips match the SHA-256 in `fetch_tools.py`. A clean-room re-download via `fetch_tools.py` was **not** run.

## Review
- Code review and security review were done by me inline (read-through of the highest-risk code: CIF parser,
  mapper, statistics, dashboard iframe; grep for unsafe calls and private data). The `/code-review` and
  `/security-review` tools need a git diff and the repository has no commits, so they were not run.
  Trail of Bits skills were declined by the owner earlier and not used.
- Findings fixed: third-party author e-mail addresses in `references/curated_records.json` (removed, 31);
  deprecated Streamlit calls; dark-theme contrast; wrong counts in two audits.

## Before publishing (owner decisions needed)
1. (Done 2027-01-01) Windows username and local paths scrubbed from all text files and logs; `scripts/scrub_local_paths.py` repeats it.
2. (Done) LICENSE holder and report author set to Syed Usman Razi.
3. Local commit made with the owner's GitHub noreply address; **no push has been made and none will be without the owner's go-ahead after reviewing the upload list.**
4. Large/ignored items: `tools/` and `structures/*.cif` are git-ignored; `data/raw/genomes/*.gb` are ignored.
