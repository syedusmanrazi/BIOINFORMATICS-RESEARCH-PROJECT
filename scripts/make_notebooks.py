"""Generate and execute notebooks/01..07.

The notebooks are thin, honest views of the pipeline: they load the stored outputs, re-compute the cheap
steps (conservation, statistics) from the raw alignment and structure tables, and assert that the
re-computation matches the stored results. Heavy or network-dependent steps (NCBI retrieval, MAFFT,
IQ-TREE) are not re-run inside notebooks; the cell text says which script does that.
Run:  python scripts/make_notebooks.py          (writes and executes; use --no-exec to skip execution)
"""

from __future__ import annotations

import sys
from pathlib import Path

import nbformat as nbf
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
NB = ROOT / "notebooks"
NB.mkdir(exist_ok=True)

SETUP = """import sys
from pathlib import Path
import pandas as pd, numpy as np
from IPython.display import Image, Markdown, display
ROOT = Path.cwd().resolve().parent          # notebooks/ is one level below the repo root
sys.path.insert(0, str(ROOT / "scripts"))
T, FIG = ROOT / "results" / "tables", ROOT / "results" / "figures"
pd.set_option("display.width", 200, "display.max_columns", 30)"""


def md(t):
    return nbf.v4.new_markdown_cell(t)


def code(t):
    return nbf.v4.new_code_cell(t)


NOTEBOOKS = {
"01_data_collection": [
    md("# 01 · Data collection\nProvenance of every sequence. Retrieval itself (NCBI Entrez, network) is done by `scripts/discover_g_proteins.py`, "
       "`fetch_candidate_metadata.py`, `select_sequences.py` and `build_manifest.py`; this notebook inspects their outputs.\n\n"
       "**Integrity checks.** Every selected protein was verified against the translation of its source genome CDS."),
    code(SETUP),
    code("m = pd.read_csv(ROOT/'data/metadata/master_manifest.csv')\n"
         "print(len(m), 'verified records; translation matches:', m.translation_matches_protein.value_counts().to_dict())\n"
         "m[['seq_id','species','protein_accession','source_genome_accession','length','country','collection_year','selection_reason']]"),
    code("sel = pd.read_csv(ROOT/'data/metadata/selection_log.csv'); print(len(sel), 'rows in selection log'); sel.head(12)"),
    code("assert (m.translation_matches_protein == 'yes').all(), 'a protein does not match its genome CDS'\n"
         "print('OK: all', len(m), 'proteins match their genome CDS translation')"),
],
"02_quality_control": [
    md("# 02 · Sequence quality control\nExclusions are never silent: each goes in `qc_exclusions.csv` with a reason."),
    code(SETUP),
    code("qc = pd.read_csv(ROOT/'data/metadata/qc_report.csv'); qc.head(20)"),
    code("ex = pd.read_csv(ROOT/'data/metadata/qc_exclusions.csv'); ex"),
    code("from fasta_io import read_fasta\n"
         "cur = [r[0] for r in read_fasta(ROOT/'data/curated/g_proteins_curated.fasta')]\n"
         "m = pd.read_csv(ROOT/'data/metadata/master_manifest.csv')\n"
         "assert set(m.seq_id) - set(cur) == set(ex.seq_id), 'excluded set does not match the logged exclusions'\n"
         "print(len(cur), 'curated sequences;', len(ex), 'logged exclusions; every dropped sequence is accounted for')"),
],
"03_alignment": [
    md("# 03 · Multiple sequence alignment\nMAFFT L-INS-i (`scripts/align_g.py`, needs `tools/mafft`). The alignment is verified here: removing gaps "
       "must return exactly the curated sequences."),
    code(SETUP),
    code("from fasta_io import read_fasta\nfrom msa_utils import read_alignment\n"
         "ids, aln = read_alignment(ROOT/'data/curated/g_alignment.fasta')\n"
         "cur = {r[0]: r[2] for r in read_fasta(ROOT/'data/curated/g_proteins_curated.fasta')}\n"
         "assert all(a.replace('-','') == cur[i] for i, a in zip(ids, aln)), 'alignment does not reproduce the input sequences'\n"
         "print(len(ids), 'sequences x', len(aln[0]), 'columns: alignment reproduces every input sequence exactly')"),
    code("display(Markdown((T/'alignment_summary.md').read_text(encoding='utf-8')))"),
    code("Image(str(FIG/'fig02a_alignment_overview.png'))"),
],
"04_phylogeny": [
    md("# 04 · Phylogeny\nIQ-TREE 2.4.0 (`scripts/phylo_g.py`, needs `tools/iqtree2`). Not re-run here (minutes of compute); the stored outputs are shown and "
       "the key numbers re-read from the IQ-TREE logs."),
    code(SETUP),
    code("display(Markdown((T/'phylogeny_summary.md').read_text(encoding='utf-8')))"),
    code("import re\nlog = (ROOT/'results/trees/primary/g_protein_ml.iqtree').read_text(encoding='utf-8', errors='replace') if (ROOT/'results/trees/primary/g_protein_ml.iqtree').exists() else ''\n"
         "print([l for l in log.splitlines() if 'Best-fit model' in l or 'Log-likelihood of the tree' in l][:3] or 'see phylogeny_summary.md')"),
    code("Image(str(FIG/'fig01_ml_tree.png'))"),
    md("**Reading the tree.** The order of Cedar, Ghana and the Langya/Mojiang lineages has weak support (52/64); this is a gene tree, midpoint-rooted for display, with no outgroup."),
],
"05_conservation": [
    md("# 05 · Per-position conservation\nRecomputes entropy from the alignment and checks it against `per_position_conservation.csv`."),
    code(SETUP),
    code("from conservation_g import weighted_counts, metrics\nfrom msa_utils import read_alignment\n"
         "man = pd.read_csv(ROOT/'data/metadata/master_manifest.csv').set_index('seq_id')\n"
         "ids, aln = read_alignment(ROOT/'data/curated/g_alignment.fasta')\n"
         "sp = np.array([man.loc[i,'species'] for i in ids])\n"
         "w = np.array([1/(sp==s).sum() for s in sp])\n"
         "H = metrics(weighted_counts(aln, w))['entropy']\n"
         "tab = pd.read_csv(T/'per_position_conservation.csv')\n"
         "assert np.allclose(np.nan_to_num(H), np.nan_to_num(tab.entropy_bits_species_weighted.values), atol=1e-3)\n"
         "print('OK: recomputed species-weighted entropy matches the stored table for all', len(H), 'columns')"),
    code("an = tab[tab.analysis_column]; print(len(an), 'analysis columns; mean species-weighted entropy %.3f bits' % an.entropy_bits_species_weighted.mean())"),
    code("Image(str(FIG/'fig03_conservation_profile.png'))"),
    code("Image(str(FIG/'fig06_conservation_heatmap.png'))"),
],
"06_structural_analysis": [
    md("# 06 · Structural interface analysis\nOwn mmCIF parser + SciPy (`scripts/structure_utils.py`, `structural_analysis.py`); Bio.PDB is blocked on the analysis PC. "
       "Structures are downloaded by `scripts/download_structures.py` (not stored in the repository)."),
    code(SETUP),
    code("qc = pd.read_csv(T/'structure_mapping_qc.csv'); qc[['pdb_id','virus','receptor','viral_chains','local_alignment_identity','observed_residues_unmapped','fraction_sifts_offset_equals_mapped_position']]"),
    code("res = pd.read_csv(T/'interface_residues_all.csv')\n"
         "assert (qc.fraction_sifts_offset_equals_mapped_position == 1).all() and (qc.local_alignment_identity == 1).all()\n"
         "contacts = res[res['contact_4.5A']]\n"
         "assert contacts.full_length_position.notna().all(), 'a contact residue is unmapped'\n"
         "print('OK: mapping matches SIFTS for every observed residue; every contact residue is mapped')\n"
         "contacts.groupby(['pdb_id','viral_chain']).size().unstack(fill_value=0)"),
    code("# hand check: Nipah G (2VSM) residues often discussed as ephrin-B2 contacts\n"
         "n = contacts[contacts.pdb_id=='2VSM'].set_index('full_length_position')\n"
         "n.loc[[501,504,505,530,533,581,588], ['aa','reference_aa','alignment_column','min_heavy_atom_distance_A']]"),
    code("Image(str(FIG/'fig04_interface_map.png'))"),
    code("import subprocess\nr = subprocess.run([sys.executable, '-m', 'unittest', 'discover', '-s', str(ROOT/'tests'), '-p', 'test_structure_utils.py'], capture_output=True, text=True)\nprint(r.stderr.strip().splitlines()[-1])"),
],
"07_statistics": [
    md("# 07 · Statistics\nPrimary analysis (fixed before testing): species-weighted entropy, union of contact columns from 8 structures at 4.5 Å vs all other analysis columns; "
       "circular-shift permutation test and block bootstrap. Re-run here with the stored seed and compared with the stored result."),
    code(SETUP),
    code("import stats_g as S\nfrom conservation_g import GAP_CUTOFF\nfrom msa_utils import gap_fraction, read_alignment\n"
         "man = pd.read_csv(ROOT/'data/metadata/master_manifest.csv').set_index('seq_id')\n"
         "res = pd.read_csv(T/'interface_residues_all.csv')\n"
         "ids, aln, sp = S.load_alignment(ROOT/'data/curated/g_alignment.fasta', man)\n"
         "n = len(aln[0]); analysis = gap_fraction(aln) <= GAP_CUTOFF\n"
         "ent, dom = S.entropy_dominant(aln, sp)\n"
         "lab = np.zeros(n, bool); cols = res[res['contact_4.5A'] & (res.alignment_column != '')].alignment_column.astype(int)\n"
         "lab[cols.values-1] = True\n"
         "obs, p, ns = S.perm_p(ent, lab, analysis)\n"
         "stored = pd.read_csv(T/'contact_vs_noncontact_stats.csv').iloc[0]\n"
         "print(f'recomputed: diff={obs:.3f} bits, perm p={p:.4f} ({ns} shifts)')\n"
         "print(f'stored:     diff={stored[\"difference\"]:.3f} bits, perm p={stored.perm_p_one_sided:.4f}')\n"
         "assert abs(obs-stored['difference'])<1e-3 and abs(p-stored.perm_p_one_sided)<1e-3"),
    code("pd.read_csv(T/'contact_vs_noncontact_stats.csv').drop(columns=['tier','n_shifts'], errors='ignore')"),
    code("Image(str(FIG/'fig05_contact_vs_noncontact.png'))"),
    md("**Interpretation.** The primary comparison is not significant. All estimates share a negative sign, but only two of twenty secondary analyses "
       "have nominal p < 0.05 and none is multiplicity-corrected. This is descriptive evidence about six lineages, not evidence of selection."),
],
}


def main() -> int:
    execute = "--no-exec" not in sys.argv
    for name, cells in NOTEBOOKS.items():
        nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"}})
        path = NB / f"{name}.ipynb"
        if execute:
            NotebookClient(nb, timeout=900, kernel_name="python3", resources={"metadata": {"path": str(NB)}}).execute()
        nbf.write(nb, path)
        print(("executed " if execute else "wrote ") + path.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
