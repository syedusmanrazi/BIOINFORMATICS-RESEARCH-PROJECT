# Data sources and retrieval provenance

All retrieval ran on 2026-12-31 (UTC timestamps in each CSV). Scripts: `scripts/`.

| Data | Source | Access | Script |
|---|---|---|---|
| Core genomes AF212302.2, AF017149.3, JQ001776.1, HQ660129.1 | NCBI Nucleotide | Entrez efetch (gb) | `build_manifest.py` (genomes cached in `data/raw/genomes/`) |
| Protein discovery (3,194 records) | NCBI Protein, taxids 260964 (Henipavirus), 2971765 (Langya), 1474807 (Mojiang) | Entrez esearch/esummary | `discover_g_proteins.py` |
| Candidate GenPept records (252) | NCBI Protein | Entrez efetch (gp) | `fetch_candidate_metadata.py` |
| Selection | derived | MAFFT p-distance, farthest-point rule | `select_sequences.py` |
| Structures | RCSB PDB | REST (data.rcsb.org) | `validate_structures.py` |
| Literature | Europe PMC | REST | `literature_search.py` |

Notes
- Langya and Mojiang virus are not returned by the genus-level Henipavirus taxon query in
  Entrez; they were found by direct search and queried by their own taxids.
- Country and collection date come from the source nucleotide record (`/geo_loc_name`,
  `/country`, `/collection_date`). Where the record has none (AF212302.2, AF017149.3),
  the field is blank; it was not filled from memory.
- UniProt was not queried for sequences in this phase (Q9IH62, O89343 etc. are referenced
  via RCSB SIFTS for structure mapping only).
- Entrez requests use a generic client identity and are throttled to < 3 requests/s.
