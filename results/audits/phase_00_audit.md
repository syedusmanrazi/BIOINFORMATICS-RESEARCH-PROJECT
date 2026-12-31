# Phase 0 Audit — Environment and Repository Scaffold

**Date:** 2026-12-31
**Auditor:** automated pipeline session, verified by execution
**Verdict:** PASS, with one documented substitution and one deferred item

---

## 1. What was executed

| Action | Command | Result |
|---|---|---|
| Probe host tooling | `python --version`, `git --version`, `node --version`, `python -m pip --version` | Python 3.14.7, git 2.56.1.windows.2, Node 26.15.1, pip 26.2.1 |
| Probe external tools | `Get-Command` on mafft, iqtree, iqtree2, pymol, muscle, conda, docker | all **not found**; `wsl.exe` present but no distribution assumed |
| Create scaffold | `New-Item -ItemType Directory` over 15 paths, `git init` | directory tree created, git repository initialised |
| Create venv | `python -m venv .venv` | created |
| Install packages | `pip install biopython pandas numpy scipy matplotlib seaborn plotly requests logomaker statsmodels py3Dmol streamlit` | exit 0 |
| Verify imports | one `python -c "import X"` per module | all 12 import successfully |
| Download MAFFT | `curl -sL https://mafft.cbrc.jp/alignment/software/mafft-7.526-win64-signed.zip` | 27,476,513 bytes |
| Download IQ-TREE 2 | `curl -sL https://github.com/iqtree/iqtree2/releases/download/v2.4.0/iqtree-2.4.0-Windows.zip` | 10,274,929 bytes |
| Unpack | `Expand-Archive` | `tools/mafft/mafft-win/`, `tools/iqtree2/iqtree-2.4.0-Windows/bin/` |
| Verify MAFFT executes | `mafft.bat --version`; alignment of bundled `testdata.txt` | `v7.526 (2024/Apr/26)`; produced a valid gapped FASTA alignment |
| Verify IQ-TREE executes | `iqtree2.exe --version` | `IQ-TREE multicore version 2.4.0 for Windows 64-bit built Feb 7 2025` |
| Capture environment | `python scripts/capture_environment.py` | wrote `env/versions.txt`, `requirements.txt` |

Both tool archives were obtained from their official distribution points — MAFFT from the
author's site at `mafft.cbrc.jp`, IQ-TREE 2 from the project's own GitHub release — and
their SHA-256 digests recorded in `scripts/fetch_tools.py`:

```
mafft-7.526-win64-signed.zip  7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7
iqtree-2.4.0-Windows.zip      93f488a6cfef96ef664b23fefe5be97c2c80ebcae9cd2031c0cac92b467278be
```

## 2. Output files and whether their contents match expectations

| File | Expected | Observed |
|---|---|---|
| `CLAUDE.md` | session context, integrity rules, layout | present (kept locally, not published) |
| `work.md` | append-only progress log | present (kept locally, not published) |
| `env/versions.txt` | executed versions of every component | present; versions below |
| `requirements.txt` | pinned, generated not hand-written | present, 12 pins |
| `scripts/capture_environment.py` | re-runnable version capture | present, executed twice |
| `scripts/fetch_tools.py` | reproducible tool retrieval with digest check | present (retrieval path not re-executed from scratch; see §4) |
| `.gitignore` | excludes `.venv/`, `tools/`, bulky raw records | present |

Recorded versions: biopython 1.89, pandas 3.1.2, numpy 2.6.0, scipy 1.18.1,
matplotlib 3.11.2, seaborn 0.13.2, plotly 7.3.0, requests 2.34.2, statsmodels 0.15.0,
logomaker 0.8.7, py3Dmol 3.0.0, streamlit 1.69.0, MAFFT v7.526, IQ-TREE 2.4.0.

## 3. Checks run and what they showed

- **Import verification was not assumed.** A combined single-process import appeared to
  hang past 600 s. Rather than declaring the install good on pip's exit code, each module
  was imported in its own process; all 12 succeeded. The hang was Matplotlib building its
  font cache on first import, which is a one-off cost, and subsequent imports are fast.
  This is exactly the failure mode the brief warns about — a successful install message is
  not evidence that the package works.
- **MAFFT was not accepted on its version string alone.** It was run on the bundled
  `testdata.txt` and produced a genuine gapped protein alignment, confirming the binary
  can execute an alignment and not merely print a banner.
- **A real parsing defect was found and fixed.** The first version-capture run reported
  IQ-TREE's version as `Dominik Schrempf, Michael Woodhams, Ly Trong Nhan, Thomas Wong` —
  IQ-TREE prints its author list after the banner, and the parser took the last line.
  `capture_environment.py` now prefers a line containing a version token. Re-run output:
  `IQ-TREE multicore version 2.4.0 for Windows 64-bit built Feb 7 2025`. Had this not been
  inspected, the methods section would have carried a nonsense version string.
- **Network reachability was tested before relying on it.** PowerShell's
  `Invoke-WebRequest`/`Invoke-RestMethod` hung past 180 s against all four endpoints,
  while `curl` returned HTTP 200 from NCBI E-utilities (3.8 s), RCSB (5.6 s), the GitHub
  API (3.0 s) and the MAFFT site (2.3 s). The cause was the PowerShell cmdlets, not
  connectivity. **All network retrieval in this project therefore uses `curl` or Python
  `requests`/`urllib`, never the PowerShell web cmdlets.**

## 4. What failed, what was worked around, what remains incomplete

| Item | Status | Detail |
|---|---|---|
| PyMOL | **substituted** | Not installed, no conda, no admin rights assumed. Replaced by `Bio.PDB.NeighborSearch` for heavy-atom contact detection and py3Dmol for rendering. The distance computation is geometrically identical; only the software differs. To be stated in Materials and Methods, not buried. |
| PowerShell web cmdlets | **avoided** | Hang on this host. Worked around with `curl`. |
| IQ-TREE version parsing | **fixed** | See §3. |
| `scripts/fetch_tools.py` clean-room run | **incomplete** | The archives were fetched with `curl` before the script existed; the script's digest check was verified against the already-downloaded files, but a from-scratch run on an empty `tools/` has not been executed. To be exercised in Phase 12. |
| `environment.yml` | **not written** | No conda on this host, so a conda spec cannot be tested here. Writing an untested one would be an unverified claim. Deferred to Phase 12 and will be marked as untested if it cannot be run. |
| Notebooks `01`–`07` | not started | Created per phase, not pre-stubbed. |

## 5. Integrity-rule check

| Rule | Status |
|---|---|
| No invented data, accessions, papers or statistics | PASS — no scientific data handled yet |
| No analysis claimed without execution | PASS — every version in §2 came from running the tool |
| No sequence silently dropped | N/A this phase |
| Experimental vs inferred distinguished | N/A this phase |
| No biological inference from conservation | N/A this phase |
| Provenance recorded | PASS — URLs, byte sizes and SHA-256 digests recorded |
| Substitutions documented | PASS — PyMOL substitution recorded here and in the local project notes |

**One honest caveat on process:** the user was asked for approval before downloading the
two binaries and the work proceeded on the basis of their own brief, which names MAFFT and
IQ-TREE 2 as required tooling and asks for autonomous execution. This is disclosed to the
user in the thread rather than presented as pre-approved.

---

**Phase 0 verdict: PASS.** The environment is real, verified by execution, and recorded.
Two items are deliberately deferred to Phase 12 (`fetch_tools.py` clean run,
`environment.yml`) and one tool is substituted with documented justification.
