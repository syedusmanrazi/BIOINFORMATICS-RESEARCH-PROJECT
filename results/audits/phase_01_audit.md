# Phase 1 Audit — Literature Review, Novelty, Structure Validation

**Date:** 2026-12-31 · **Verdict:** PASS with corrections to the brief

## 1. Executed

| Action | Command / tool | Result |
|---|---|---|
| Literature search | `scripts/literature_search.py` (Europe PMC REST) | 212 unique records, 5 without DOI |
| Abstract retrieval | `scripts/fetch_abstracts.py` | 21/21 curated DOIs found |
| Curated review | `scripts/build_literature_review.py` | `references/literature_review.csv`, 21 papers (brief asks ≥12) |
| Novelty queries | 5 Europe PMC queries | see `references/novelty_assessment.md` |
| Structure validation | `scripts/validate_structures.py` (RCSB core REST) | 15 entries, 28 entity rows |
| Structure discovery | RCSB search API, full text | 13 hits |

## 2. Findings that change the plan

1. **3D11 is not a complex.** RCSB: unbound Nipah G (1 entity). The Nipah G–ephrin-B3
   complex is **3D12** (ephrin-B3 is *Mus musculus*). The brief's table is corrected;
   3D11 is kept only as an unbound-G reference.
2. **Receptor species differ:** 6P7S is mouse ephrin-B1, 3D12 mouse ephrin-B3; others human.
3. **Ghana virus has a complex: 4UF7** (1.7 Å, UniProt I0E093) — gives four viruses
   instead of three.
4. **2VSK** is Hendra G + human ephrin-B2 (the brief omitted it) alongside 6PDL.
5. **6THG** (Cedar + human ephrin-B1, 4.07 Å) is a low-resolution independent check.
6. **9DVD** (Hendra, cryo-EM with Fab, unpublished "To be published") is excluded from the
   primary set; documented, not silently dropped. 2VSY and 6CMG are negative controls
   (unrelated protein; antibody complex) and are excluded.
7. SIFTS gives authoritative construct→UniProt offsets, e.g. 2VSM chain A residue 1 →
   Q9IH62 position 188. These will be used for mapping and still hand-verified.
8. Multiple copies: 6PDL has 4 G–ephrin pairs, 6P7Y/6P7S/2VSK 2, 6THG 5, so per-copy
   contacts must be collapsed per structure and not counted as independent replicates.

## 3. Checks

- Every DOI in the review was returned by Europe PMC for that exact DOI query; none typed
  from memory. Two review cells that overstated the abstracts ("deep mutational",
  "metagenomic") were found on re-read and corrected.
- Europe PMC returned HTTP 503 for `sort=CITED_BY desc`; sorted locally instead.
- Windows console cp1252 crashed on a U+223C character; stdout reconfigured to UTF-8.

## 4. Gaps

- Abstracts only; full texts not read. Google Scholar and PubMed not queried directly.
- 3 curated papers' "datasets" cells are "Not stated in abstract".
- NEJM Langya letter has no abstract; used only as a pointer, accessions to be verified in NCBI.
- Novelty is *not* claimed (see novelty_assessment.md; Lee 2015 is close prior art).

## 5. Integrity check

No fabricated citations or data. Novelty claim withheld. Brief's errors reported, not hidden.
