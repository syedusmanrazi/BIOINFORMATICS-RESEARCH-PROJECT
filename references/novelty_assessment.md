# Novelty assessment

**Date:** 2026-12-31 · **Status:** preliminary, scoped to what was actually searched.

## What was searched

- Europe PMC REST API, 12 topical queries (title/abstract), 212 unique records retrieved
  (`references/literature_search_raw.csv`, queries in `literature_search_log.json`).
- Five targeted novelty queries combining henipavirus terms with "Shannon entropy",
  "sequence conservation" + "interface", "multiple sequence alignment", and "comparative"
  + "glycoprotein".
- RCSB PDB full-text search for henipavirus attachment glycoprotein + ephrin (13 entries).

## What was NOT searched

Google Scholar and PubMed were not queried directly (Europe PMC indexes PubMed/MEDLINE, so
PubMed coverage is largely, not provably fully, overlapping). Full texts were not read;
the review rests on abstracts. Searches were limited to title/abstract text, so a paper
that performs this comparison in its Results without saying so in its abstract would be
missed.

## Findings

1. **No hit** for henipavirus + Shannon entropy, or for viral interface residues +
   conservation + entropy. Absence in a title/abstract search is weak evidence.
2. **Closest prior art: Lee et al. 2015 (PNAS, 10.1073/pnas.1501690112).** Compared
   Ghana virus G with Nipah/Hendra G ephrin-B2 complexes and reported "a surprisingly
   conserved mode of ephrinB2 interaction" reflecting "an ongoing evolutionary
   constraint". This is a structural-level version of the hypothesis tested here.
3. Pryce et al. 2020 and Laing et al. 2019 compare Cedar G with other henipavirus G
   structures; Oguntuyo et al. 2024 maps receptor-interfacing residues between Ghana and
   Nipah G experimentally.
4. Several G structures are not ephrin binders (Langya, Mojiang), so "henipavirus G" is
   not a uniform ephrin-binding group.

## Consequence for the project's framing

The primary question is **not claimed as new**. The defensible contribution is narrower:
a reproducible, accession-traceable pipeline that *quantifies* per-position conservation
(entropy, dominant-residue frequency) at structurally observed contact positions versus
non-contact positions, with sensitivity analysis and dependence-aware resampling. Prior
work reports the conserved binding mode qualitatively; whether this quantitative contrast
exists elsewhere has not been excluded.

Do **not** write "first", "novel finding" or "has not been studied" in the report.
