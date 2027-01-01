"""Build a fully static copy of the dashboard for hosting on a CDN (e.g. Vercel).

Why this exists: `dashboard/app.py` is a Streamlit app, which needs a long-running Python
process and a WebSocket connection. Vercel's Python runtime serves ASGI/WSGI functions, not
persistent servers, so Streamlit cannot run there. This script emits `web/`, a static site that
reproduces the same sections from exactly the same files in `results/` and `data/`; nothing is
re-computed and nothing is hard-coded, so the static site cannot drift from the analysis either.

Differences from the Streamlit app, by design:
  * tables are rendered client-side from JSON instead of being paged by the server;
  * the 3D viewer reads pre-extracted per-copy mmCIF subsets instead of building them on request.

Run from the repository root:

    .\\.venv\\Scripts\\python.exe scripts\\build_static_site.py
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import style  # noqa: E402

T = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures"
AUD = ROOT / "results" / "audits"
OUT = ROOT / "web"

FIGURES = [
    "fig01_ml_tree.png",
    "fig02a_alignment_overview.png",
    "fig03_conservation_profile.png",
    "fig04_interface_map.png",
    "fig05_contact_vs_noncontact.png",
    "fig06_conservation_heatmap.png",
]


def subset_cif(path: Path, chains: tuple[str, ...]) -> str:
    """Minimal mmCIF with only the model-1 ATOM rows of the given author chains."""
    names: list[str] = []
    rows: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("_atom_site."):
            names.append(line.strip())
        elif names and line.startswith(("ATOM", "HETATM")):
            f = line.split()
            if (
                f[0] == "ATOM"
                and f[names.index("_atom_site.auth_asym_id")] in chains
                and f[names.index("_atom_site.pdbx_PDB_model_num")] == "1"
            ):
                rows.append(line)
    return "data_subset\nloop_\n" + "\n".join(names) + "\n" + "\n".join(rows) + "\n#\n"


def jdump(obj, name: str) -> int:
    p = OUT / "data" / name
    p.write_text(json.dumps(obj, separators=(",", ":")), encoding="utf-8")
    return p.stat().st_size


def main() -> None:
    manifest = pd.read_csv(ROOT / "data/metadata/master_manifest.csv").drop(columns=["sequence"])
    excl = pd.read_csv(ROOT / "data/metadata/qc_exclusions.csv")
    cons = pd.read_csv(T / "per_position_conservation.csv")
    res = pd.read_csv(T / "interface_residues_all.csv")
    colmap = pd.read_csv(T / "column_interface_map.csv")
    stats = pd.read_csv(T / "contact_vs_noncontact_stats.csv")
    qc = pd.read_csv(T / "structure_mapping_qc.csv")
    ident = pd.read_csv(T / "pairwise_identity.csv", index_col=0)

    curated = manifest[~manifest.seq_id.isin(excl.seq_id)]
    primary = stats[stats.analysis.str.startswith("PRIMARY")].iloc[0]

    for sub in ("data", "figures", "struct", "assets"):
        (OUT / sub).mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------------- headline numbers
    meta = {
        "n_sequences": int(len(curated)),
        "n_groups": int(curated.species.nunique()),
        "n_analysis_columns": int(cons.analysis_column.sum()),
        "n_columns": int(len(cons)),
        "n_structures": int(res.pdb_id.nunique()),
        "n_contacts": int(res["contact_4.5A"].sum()),
        "primary": {
            "mean_contact": float(primary.mean_contact),
            "mean_comparison": float(primary.mean_comparison),
            "difference": float(primary["difference"]),
            "ci_low": float(primary.boot95_low),
            "ci_high": float(primary.boot95_high),
            "p": float(primary.perm_p_one_sided),
            "n_contact_columns": int(primary.n_contact_columns),
            "n_comparison_columns": int(primary.n_comparison_columns),
        },
        "n_analyses": int(len(stats)),
        "n_negative": int((stats["difference"] < 0).sum()),
        "n_nominal": int((stats.perm_p_one_sided < 0.05).sum()),
        "species_colours": style.SPECIES_COLOURS,
        "repo": "https://github.com/syedusmanrazi/BIOINFORMATICS-RESEARCH-PROJECT",
    }

    # ---------------------------------------------------------------- conservation (columnar)
    contact_cols = set(colmap[colmap.contact_4_5].alignment_column)
    n_struct = colmap[colmap.contact_4_5].groupby("alignment_column").pdb_id.nunique()
    refs = [c for c in cons.columns if c.startswith("pos_")]
    conservation = {
        "column": cons.alignment_column.tolist(),
        "analysis": cons.analysis_column.astype(bool).tolist(),
        "entropy_bits": [round(v, 4) for v in cons.entropy_bits],
        "entropy_bits_species_weighted": [round(v, 4) for v in cons.entropy_bits_species_weighted],
        "dominant_freq": [round(v, 4) for v in cons.dominant_freq],
        "dominant_freq_species_weighted": [round(v, 4) for v in cons.dominant_freq_species_weighted],
        "dominant_aa": cons.dominant_aa.fillna("-").tolist(),
        "n_distinct": cons.n_distinct.tolist(),
        "gap_frequency": [round(v, 3) for v in cons.gap_frequency],
        "contact": [bool(c in contact_cols) for c in cons.alignment_column],
        "n_struct": [int(n_struct.get(c, 0)) for c in cons.alignment_column],
        "refs": {r.replace("pos_", ""): cons[r].fillna("").astype(str).tolist() for r in refs},
    }

    # ---------------------------------------------------------------- sequences
    seq_cols = ["seq_id", "species", "protein_accession", "source_genome_accession", "length",
                "country", "collection_year", "host", "selection_reason"]
    sequences = {
        "columns": seq_cols,
        "rows": curated[seq_cols].fillna("").astype(object).values.tolist(),
        "excluded_columns": list(excl.columns),
        "excluded_rows": excl.fillna("").astype(object).values.tolist(),
        "identity": {
            "labels": list(ident.columns),
            "matrix": [[round(float(v) * (100 if ident.values.max() <= 1 else 1), 1) for v in row]
                       for row in ident.values],
        },
    }

    # ---------------------------------------------------------------- structures + 3D payloads
    structures = []
    for _, q in qc.iterrows():
        pdb = q.pdb_id
        r = res[res.pdb_id == pdb]
        copies = []
        for chain in sorted(r.viral_chain.unique()):
            rc = r[r.viral_chain == chain]
            partner = str(rc.receptor_chain.iloc[0])
            cif = ROOT / "structures" / f"{pdb}.cif"
            written = None
            if cif.exists():
                name = f"{pdb}_{chain}.cif"
                (OUT / "struct" / name).write_text(subset_cif(cif, (chain, partner)), encoding="utf-8")
                written = f"struct/{name}"
            copies.append({
                "chain": str(chain),
                "partner": partner,
                "cif": written,
                "residues": [
                    {
                        "id": str(x.pdb_residue_id), "aa": x.aa,
                        "ref": None if pd.isna(x.full_length_position) else int(x.full_length_position),
                        "col": None if pd.isna(x.alignment_column) else int(x.alignment_column),
                        "d": round(float(x.min_heavy_atom_distance_A), 3),
                        "rsa": None if pd.isna(x.relative_sasa_unbound_chain)
                        else round(float(x.relative_sasa_unbound_chain), 3),
                        "c40": bool(x["contact_4.0A"]), "c45": bool(x["contact_4.5A"]),
                        "c55": bool(x["contact_5.5A"]),
                    }
                    # only residues that touch the partner at the widest cutoff are shipped;
                    # the narrower cutoffs are subsets of this set.
                    for _, x in rc[rc["contact_5.5A"]].iterrows()
                ],
            })
        structures.append({
            "pdb": pdb, "virus": q.virus, "receptor": q.receptor,
            "reference": q.reference_sequence, "range": q.construct_range_on_reference,
            "identity": float(q.local_alignment_identity),
            "viral_chains": str(q.viral_chains), "receptor_chains": str(q.receptor_chains),
            "sifts_agreement": float(q.fraction_sifts_offset_equals_mapped_position),
            "copies": copies,
        })

    # ---------------------------------------------------------------- statistics
    stats_out = {
        "columns": [c for c in stats.columns if c not in ("n_shifts",)],
        "rows": stats[[c for c in stats.columns if c not in ("n_shifts",)]]
        .fillna("").astype(object).values.tolist(),
    }

    sizes = {
        "meta.json": jdump(meta, "meta.json"),
        "conservation.json": jdump(conservation, "conservation.json"),
        "sequences.json": jdump(sequences, "sequences.json"),
        "structures.json": jdump(structures, "structures.json"),
        "stats.json": jdump(stats_out, "stats.json"),
        "methods.json": jdump({
            "phylogeny": (T / "phylogeny_summary.md").read_text(encoding="utf-8"),
            "alignment": (T / "alignment_summary.md").read_text(encoding="utf-8"),
            "conservation": (T / "conservation_summary.md").read_text(encoding="utf-8"),
            "audits": {f.stem.replace("_", " ").title(): f.read_text(encoding="utf-8")
                       for f in sorted(AUD.glob("phase_*_audit.md"))},
            "versions": (ROOT / "env" / "versions.txt").read_text(encoding="utf-8"),
        }, "methods.json"),
    }

    for name in FIGURES:
        shutil.copy2(FIG / name, OUT / "figures" / name)
    for src, dst in (("report/report.pdf", "assets/report.pdf"), ("poster/poster.pdf", "assets/poster.pdf")):
        if (ROOT / src).exists():
            shutil.copy2(ROOT / src, OUT / dst)

    total = sum(f.stat().st_size for f in OUT.rglob("*") if f.is_file())
    print(f"web/ built: {sum(1 for f in OUT.rglob('*') if f.is_file())} files, {total/1e6:.1f} MB")
    for k, v in sizes.items():
        print(f"  data/{k:22s} {v/1024:8.1f} KB")


if __name__ == "__main__":
    main()
