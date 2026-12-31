# Phase 2 Audit - Data Collection

**Date:** 2026-12-31 · **Verdict:** PASS, with one environment blocker worked around and several items flagged for QC

## 1. Executed

| Step | Script | Result |
|---|---|---|
| Verify 4 core genomes | `build_manifest.py` (+ early probe) | All four GenBank records retrieved; each has a CDS with gene `G` (Nipah AAK29088.1 602 aa, Hendra AAC83193.2 604, Cedar AFP87279.1 622, Ghana AFH96011.1 632) |
| Discover G-like proteins | `discover_g_proteins.py` | 3,194 NCBI Protein records; 502 PDB chains, 353 G-like titles, 252 G-like + 540-700 aa + not a structure chain |
| Fetch metadata | `fetch_candidate_metadata.py` | 252 GenPept records parsed (raw file kept: `data/raw/candidates_genpept.gp`) |
| Select | `select_sequences.py` | 20 selected, 232 logged as not selected with reasons (`selection_log.csv`) |
| Verify and build manifest | `build_manifest.py` | 20/20 protein sequences identical to the `/translation` of the CDS in their source genome |

Final set: Nipah 5, Hendra 4, Cedar 3, Ghana 2, Langya 3, Mojiang 3 (target was 15-30).

## 2. Checks and what they showed

- **Annotation correctness:** for every selected protein the CDS with the matching
  `/protein_id` was located in the source genome and its translation compared with the
  protein record: 20/20 match, 20/20 gene/product look like G (none fusion, nucleo-, etc.).
- **Genus query missed targets.** The first discovery query (txid 260964) returned no
  Langya or Mojiang G proteins. A direct search found them under their own taxids
  (2971765, 1474807). The query now includes both; rerun gave 3,194 records. Had this not
  been checked, two of the six requested groups would have been silently absent.
- **Metadata:** the first manifest had empty country for all rows because newer records use
  `/geo_loc_name`, not `/country`. Fixed; countries now populate. AF212302.2 and
  AF017149.3 carry no country or date in their GenBank source features; left blank, not
  filled from memory.
- **Raw data preserved:** `data/raw/candidates_genpept.gp`, `candidates_all.fasta`,
  `selected_g_proteins.fasta`, `genomes/*.gb` are unedited.

## 3. Blocker and workaround

Windows Application Control blocks compiled Biopython modules (`Bio.SeqIO`, `Bio.Align`,
`Bio.AlignIO`, `Bio.PDB`). Biopython's pure-Python `Bio.Entrez`, `Bio.GenBank` and `Bio.Seq`
work. Workaround: own FASTA reader/writer and Bio.GenBank parsing; Phase 7 will use a
purpose-written mmCIF parser plus SciPy `cKDTree` instead of `Bio.PDB`. The policy was not
bypassed. This supersedes the "Bio.PDB" wording in the Phase 0 audit.

## 4. Items flagged for Phase 3 (QC)

1. **Nipah_03 (QKV44050.1, MN549407.1, Kerala India 2019)** is 26% p-distance from the
   Nipah reference over non-gap columns, far above the 12-19% of other Nipah picks. Needs
   inspection for misannotation, frameshift or true divergence before it is trusted.
2. **Probable duplicates:** Ghana_01/Ghana_02 (HQ660129 and its RefSeq NC_025256) and
   Cedar_01/Cedar_03 (JQ001776 and RefSeq NC_025351) are likely identical sequences;
   QC must collapse them explicitly, not silently.
3. Mojiang_02 (XXL23933.1) is a metagenome-assembled (MAG) record; evidence status noted.
4. Nipah and Hendra picks are only 5 and 4 of 210 candidates; conclusions are about this
   sample, which is chosen by divergence (it deliberately over-represents diversity).
5. Out-of-scope henipaviruses (Camp Hill, shrew viruses, Angavokely, etc., 25 records) are
   logged but not analysed; the tree therefore has no outgroup (midpoint rooting later).

## 5. Gaps

UniProt was not queried for sequences. NCBI Virus web portal was not used (Entrez used
instead). Collection metadata is blank for two core genomes.

## 6. Integrity check

No invented accessions or metadata. Every number above comes from a script output.

## 7. Correction made during Phase 3 (post-hoc, disclosed)

While investigating the flagged Nipah_03 isolate, 137 of its 602 residues were found to be
`X` (masked, low-coverage sequence), not true divergence. This exposed a flaw in my
selection rule: the farthest-point criterion counted `X` as a mismatch, so it preferentially
selected sequences with long runs of `X` (45-137 ambiguous residues in 6 of the 20 picks).
Fix: (a) `X/B/Z/J/U/O/*` are now ignored when computing distance; (b) records with more than
1% ambiguous residues are ineligible (this threshold was chosen after seeing the data, to
exclude masked sequence; 26 of 252 candidates had any ambiguity). Selection and manifest
were re-run. The final 20 differ from the first 20 for Nipah (4 of 5) and Hendra (3 of 4);
the numbers quoted in sections 1 and 4 refer to the superseded run. Every selection and
manifest result in later phases uses the corrected rule. Lesson: a selection heuristic must be checked for artefacts before its output is trusted.
