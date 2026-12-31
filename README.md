<div align="center">

# Evolutionary conservation of the ephrin-binding interface in henipavirus G glycoproteins

**A comparative sequence and structural bioinformatics study**

![Python](https://img.shields.io/badge/python-3.14-3776AB?logo=python&logoColor=white)
![Tests](https://img.shields.io/badge/tests-9%20passing-2EA44F)
![Phylogenetics](https://img.shields.io/badge/MAFFT%20%C2%B7%20IQ--TREE%202-bioinformatics-0072B2)
![Dashboard](https://img.shields.io/badge/dashboard-Streamlit-FF4B4B?logo=streamlit&logoColor=white)
![License](https://img.shields.io/badge/license-MIT-lightgrey)
![Status](https://img.shields.io/badge/status-complete%20%C2%B7%20not%20peer%20reviewed-orange)

[Report (PDF)](report/report.pdf) · [Poster (PDF)](poster/poster.pdf) · [Figures](results/figures/) · [Phase audits](results/audits/) · [Dashboard](#interactive-dashboard)

</div>

---

## The question

The attachment glycoprotein **G** of henipaviruses (Nipah, Hendra, Cedar, Ghana, Langya, Mojiang and relatives) docks onto
host **ephrin** receptors. Crystal structures show which G residues touch ephrin.

> **Are those experimentally observed contact residues more conserved across the genus than the rest of the protein?**

## Headline result

| | |
|---|---|
| **Primary test** (pre-specified) | Contact columns: **1.37 bits** mean entropy vs **1.47 bits** for all other columns |
| **Difference** | **−0.10 bits**, 95% block-bootstrap CI −0.28 to +0.06 |
| **Inference** | Circular-shift permutation, **p = 0.17**: *not distinguishable from no difference* |
| **Sensitivity** | All 21 analyses (primary + 20 secondary) have a negative sign; 2 of the 20 secondary ones reach nominal *p* < 0.05, uncorrected for multiple testing |

<p align="center">
  <img src="results/figures/fig05_contact_vs_noncontact.png" width="92%" alt="Contact versus non-contact conservation">
</p>

**How to read this.** The data lean toward contact residues being slightly less variable, but six lineages (one with a single
sequence), chosen for divergence, give little power. The honest conclusion is *"not demonstrably more conserved in this sample;
worth a larger, codon-aware follow-up"*. Conservation here is descriptive: it is not evidence of selection, receptor specificity
or infectivity, and no selection analysis was run.

## What is in this repository

| Deliverable | Where |
|---|---|
| 10-page report with 24 verified references | [`report/report.pdf`](report/report.pdf) |
| A1 scientific poster | [`poster/poster.pdf`](poster/poster.pdf) |
| 7 publication-quality figure panels + captions | [`results/figures/`](results/figures/) |
| Interactive Streamlit dashboard | [`dashboard/`](dashboard/) |
| 7 executed notebooks (one per pipeline stage) | [`notebooks/`](notebooks/) |
| One written audit per project phase + final QC checklist | [`results/audits/`](results/audits/) |
| Unit and smoke tests | [`tests/`](tests/) |

<table>
<tr>
<td width="50%"><img src="results/figures/fig04_interface_map.png" alt="Interface map"><br><sub><b>Fig. 4</b> Ephrin-contact columns in 8 crystal structures, mapped onto the alignment.</sub></td>
<td width="50%"><img src="results/figures/fig01_ml_tree.png" alt="Maximum-likelihood tree"><br><sub><b>Fig. 1</b> Maximum-likelihood tree of G proteins (FLU+G4; midpoint-rooted for display).</sub></td>
</tr>
</table>

## Pipeline at a glance

```
NCBI Protein / Nucleotide ──► 20 verified G proteins ──► QC ──► 17 curated sequences
                                                                  │
                      MAFFT L-INS-i ◄─────────────────────────────┘
                           │
                           ├──► IQ-TREE 2 (ModelFinder, UFBoot2, SH-aLRT) ──► Fig. 1
                           └──► per-column entropy (species-weighted)      ──► Figs. 3, 6
RCSB PDB (8 complexes) ──► own mmCIF parser + SciPy, 4.5 Å contacts, SIFTS-checked mapping ──► Fig. 4
                           └──────────────► permutation + block-bootstrap statistics ────────► Fig. 5
```

| Stage | Script | Main output |
|---|---|---|
| Discovery, selection, verification | `discover_g_proteins.py`, `select_sequences.py`, `build_manifest.py` | `data/metadata/master_manifest.csv` |
| Sequence QC | `qc_sequences.py` | `data/curated/g_proteins_curated.fasta`, `qc_exclusions.csv` |
| Alignment | `align_g.py` | `data/curated/g_alignment.fasta` |
| Phylogeny | `phylo_g.py` | `results/trees/g_protein_ml.treefile` |
| Conservation | `conservation_g.py` | `results/tables/per_position_conservation.csv` |
| Structures | `download_structures.py`, `structural_analysis.py` | `results/tables/interface_residues_all.csv` |
| Statistics | `stats_g.py` | `results/tables/contact_vs_noncontact_stats.csv` |
| Report, poster, notebooks | `build_report.py`, `build_poster.py`, `make_notebooks.py` | `report/`, `poster/`, `notebooks/` |

## Quick start

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -s tests          # 9 tests
.\.venv\Scripts\python.exe scripts\fetch_tools.py                  # MAFFT 7.526 + IQ-TREE 2.4.0, SHA-256 verified
```

Run each pipeline script from the repository root as `.\.venv\Scripts\python.exe scripts\<name>.py` (in the order of the
table above; the first stage needs network access to NCBI). All results in the report are generated from the files in
`results/`.

**Conda.** `environment.yml` was built with conda 26.11.0 on Linux (WSL2, Python 3.15.3): imports worked, the 9 tests passed and the
primary statistic was reproduced. It has not been tested on Windows. MAFFT and IQ-TREE are external binaries (`fetch_tools.py`, or
`mafft` / `iqtree` from bioconda).

### Interactive dashboard

```powershell
.\.venv\Scripts\python.exe scripts\download_structures.py          # only for the 3D viewer
.\.venv\Scripts\python.exe -m streamlit run dashboard\app.py
```

Sections: overview, sequences, conservation explorer (weighting, metric, residue numbering of a chosen reference), phylogeny,
3D structures (contact residues at 4.0 / 4.5 / 5.5 Å), statistics, methods and audits. The 3D viewer loads 3Dmol.js from a CDN.

## Methods in brief

- **Data.** 3,194 G records discovered in NCBI Protein, 252 candidates retrieved, 20 selected by a fixed farthest-point rule and each
  verified against the CDS translation of its source genome; 3 exact duplicates excluded and logged → **17 sequences**
  (Nipah 5, Hendra 4, Cedar 2, Ghana 1, Langya 3, Mojiang 2).
- **Alignment and tree.** MAFFT v7.526 L-INS-i (672 columns, 604 usable); IQ-TREE 2.4.0, FLU+G4 by BIC, 1,000 UFBoot2 + 1,000
  SH-aLRT; topology identical on a trimmed alignment and under LG+G4.
- **Conservation.** Shannon entropy per column with gaps excluded; **species-weighted** so well-sampled viruses do not dominate.
- **Interface.** 8 complexes (2VSM, 3D12, 2VSK, 6PDL, 6P7Y, 6P7S, 4UF7, 6THG); residue within 4.5 Å of the partner ephrin chain;
  numbering mapped three ways (PDB author number → full-length position → alignment column) and checked against SIFTS.
- **Statistics.** Columns are not independent, so inference uses a circular-shift permutation test and a block bootstrap, not a
  naive test across columns. The primary analysis was fixed before testing; everything else is labelled secondary.

## Known environment constraint

On the Windows development PC, Smart App Control / Application Control blocks some compiled Biopython extensions
(`Bio.SeqIO`, `Bio.Align`, `Bio.PDB`) and conda's own executable. The policy was **not** bypassed. Replacements are in
`scripts/` (`fasta_io.py`, `structure_utils.py`) and are unit-tested; `Bio.Entrez` and `Bio.GenBank` work.

## Limitations

- Six virus groups, Ghana a single sequence, chosen to maximise divergence: low statistical power.
- Columns are autocorrelated and lineages share ancestry; permutation and block bootstrap handle the first, not the second.
- Alignment at 20–30% identity can be locally wrong; the deepest branches of the tree are weakly supported.
- Contacts are geometric (crystal structures, 1.7–4.07 Å), not binding energies. Cedar contributes 3 of the 8 structures;
  Langya and Mojiang have no ephrin complex.
- **Novelty is not claimed.** Related structural work already compared ephrin-B2 recognition across Nipah, Hendra and Ghana G.
  The literature was screened from abstracts, in Europe PMC only.
- Sequence selection gained an ambiguity-code criterion after inspecting a first selection (post hoc; documented in the Phase 2 audit).

## Integrity and provenance

Every sequence, structure and reference traces to NCBI, RCSB, Europe PMC or Crossref; no data, accessions or citations were
invented. Each phase ended with a written audit that records what was run, what failed and what is incomplete
([`results/audits/`](results/audits/)). Tool versions, parameters, seeds and checksums are in `env/versions.txt`.

## AI assistance

The analysis, code and first draft of the report were produced with **Claude** (Anthropic) working under the repository owner's
direction, and were audited phase by phase. Nothing here has been peer reviewed.

## License

MIT. Copyright © 2026 Syed Usman Razi. See [`LICENSE`](LICENSE).
