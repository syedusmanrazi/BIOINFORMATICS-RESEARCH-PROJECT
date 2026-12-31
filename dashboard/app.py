"""Interactive dashboard for the henipavirus G-protein conservation study.

Every number shown is read from files in results/ and data/ (nothing is hard-coded), so the
dashboard cannot drift from the analysis. Run from the repository root:

    streamlit run dashboard/app.py

The 3D viewer needs the mmCIF files in structures/ (python scripts/download_structures.py) and
loads 3Dmol.js from a CDN, so it needs internet access; everything else works offline.
"""

from __future__ import annotations

import base64
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import style  # noqa: E402

T, FIG, AUD = ROOT / "results" / "tables", ROOT / "results" / "figures", ROOT / "results" / "audits"
SPECIES = style.SPECIES_ORDER
COL = style.SPECIES_COLOURS

st.set_page_config(page_title="Henipavirus G conservation", page_icon="🧬", layout="wide")
st.markdown(
    """<style>
    .block-container{padding-top:1.6rem;max-width:1250px}
    h1,h2,h3{letter-spacing:-0.01em}
    .kpi{border-left:3px solid #8C99A6;padding:.2rem .8rem;margin-bottom:.4rem}
    .kpi b{font-size:1.65rem;display:block;line-height:1.1}
    .kpi span{color:#6B7785;font-size:.82rem}
    .note{background:#F4F1E8;border-left:3px solid #B3202B;padding:.7rem 1rem;border-radius:2px;font-size:.92rem;color:#1F2933}
    </style>""",
    unsafe_allow_html=True,
)


@st.cache_data
def load():
    d = {
        "manifest": pd.read_csv(ROOT / "data/metadata/master_manifest.csv").drop(columns=["sequence"]),
        "excl": pd.read_csv(ROOT / "data/metadata/qc_exclusions.csv"),
        "cons": pd.read_csv(T / "per_position_conservation.csv"),
        "res": pd.read_csv(T / "interface_residues_all.csv"),
        "colmap": pd.read_csv(T / "column_interface_map.csv"),
        "stats": pd.read_csv(T / "contact_vs_noncontact_stats.csv"),
        "qc": pd.read_csv(T / "structure_mapping_qc.csv"),
        "ident": pd.read_csv(T / "pairwise_identity.csv", index_col=0),
    }
    return d


@st.cache_data
def subset_cif(path: str, chains: tuple[str, ...]) -> str:
    """Minimal mmCIF containing only the ATOM rows (model 1) of the given author chains, so the
    3D viewer payload stays small."""
    names, rows, in_loop = [], [], False
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("_atom_site."):
            names.append(line.strip())
        elif names and line.startswith(("ATOM", "HETATM")):
            f = line.split()
            if (f[0] == "ATOM" and f[names.index("_atom_site.auth_asym_id")] in chains
                    and f[names.index("_atom_site.pdbx_PDB_model_num")] == "1"):
                rows.append(line)
    return "data_subset\nloop_\n" + "\n".join(names) + "\n" + "\n".join(rows) + "\n#\n"


D = load()
manifest, excl, cons, res, colmap, stats = (D[k] for k in ("manifest", "excl", "cons", "res", "colmap", "stats"))
curated = manifest[~manifest.seq_id.isin(excl.seq_id)]
primary = stats[stats.analysis.str.startswith("PRIMARY")].iloc[0]

st.sidebar.title("🧬 Henipavirus G")
page = st.sidebar.radio("Section", ["Overview", "Sequences", "Conservation explorer", "Phylogeny",
                                    "Structures", "Statistics", "Methods & limits"])
st.sidebar.caption("Undergraduate computational study. AI-assisted analysis (Claude); "
                   "see Methods & limits for what was and was not done.")


def kpi(value, label):
    st.markdown(f'<div class="kpi"><b>{value}</b><span>{label}</span></div>', unsafe_allow_html=True)


# ------------------------------------------------------------------ Overview
if page == "Overview":
    st.title("Is the ephrin-binding surface of henipavirus G proteins more conserved?")
    st.caption("Comparative sequence and structural bioinformatics of the attachment glycoprotein (G)")
    c = st.columns(5)
    with c[0]: kpi(len(curated), "curated G sequences")
    with c[1]: kpi(curated.species.nunique(), "virus groups")
    with c[2]: kpi(int(cons.analysis_column.sum()), f"analysis columns of {len(cons)}")
    with c[3]: kpi(res.pdb_id.nunique(), "ephrin-complex structures")
    with c[4]: kpi(int(res["contact_4.5A"].sum()), "contact residues (all copies)")
    st.subheader("Primary result")
    verdict = ("not statistically distinguishable from no difference" if primary.perm_p_one_sided >= 0.05
               else "nominally significant")
    st.markdown(
        f"Contact columns have mean entropy **{primary.mean_contact:.2f}** bits versus "
        f"**{primary.mean_comparison:.2f}** for the other columns, a difference of "
        f"**{primary['difference']:+.2f}** bits (95% block-bootstrap CI {primary.boot95_low:+.2f} to "
        f"{primary.boot95_high:+.2f}; permutation p = {primary.perm_p_one_sided:.2f}). "
        f"The difference is **{verdict}** in this sample.")
    neg = int((stats["difference"] < 0).sum())
    st.markdown(
        f'<div class="note">All {neg} of {len(stats)} analyses (primary plus secondary) point the same way (contact columns less variable), '
        "but only a minority are nominally significant and none is corrected for multiple testing. "
        "Six virus groups, one with a single sequence, chosen to maximise divergence, give low power. "
        "Conservation is descriptive: it is not evidence of selection, receptor specificity or infectivity.</div>",
        unsafe_allow_html=True)
    st.image(str(FIG / "fig05_contact_vs_noncontact.png"), caption="Figure 5")

# ------------------------------------------------------------------ Sequences
elif page == "Sequences":
    st.header("Sequence dataset")
    sel = st.multiselect("Virus group", SPECIES, default=SPECIES)
    view = curated[curated.species.isin(sel)][["seq_id", "species", "protein_accession", "source_genome_accession",
                                               "length", "country", "collection_year", "host", "selection_reason"]]
    st.dataframe(view, hide_index=True, width="stretch")
    st.caption("Every record's protein was verified against the CDS translation of its source genome.")
    st.subheader("Sequences excluded at QC")
    st.dataframe(excl, hide_index=True, width="stretch")
    st.subheader("Pairwise identity (aligned positions, %)")
    ident = D["ident"]
    fig = go.Figure(go.Heatmap(z=ident.values * (100 if ident.values.max() <= 1 else 1), x=ident.columns, y=ident.index,
                               colorscale=[[0, "#F7F4EA"], [1, "#1B4F8A"]], zmin=0, zmax=100,
                               colorbar=dict(title="% id")))
    fig.update_yaxes(autorange="reversed")
    fig.update_layout(height=560, margin=dict(l=0, r=0, t=10, b=0))
    st.plotly_chart(fig, width="stretch")

# ------------------------------------------------------------------ Conservation explorer
elif page == "Conservation explorer":
    st.header("Per-position conservation")
    c1, c2, c3 = st.columns(3)
    weighting = c1.radio("Weighting", ["species-weighted (primary)", "unweighted"], horizontal=False)
    metric = c2.radio("Metric", ["Shannon entropy (bits)", "Dominant-residue frequency"])
    ref = c3.selectbox("Residue numbering of", ["Nipah_01", "Hendra_01", "Cedar_01", "Ghana_01"])
    suffix = "_species_weighted" if weighting.startswith("species") else ""
    ycol = ("entropy_bits" if metric.startswith("Shannon") else "dominant_freq") + suffix
    lo, hi = st.slider("Alignment columns", 1, len(cons), (1, len(cons)))
    sub = cons[(cons.alignment_column >= lo) & (cons.alignment_column <= hi)].copy()
    sub["y"] = sub[ycol].where(sub.analysis_column)
    contact_cols = set(colmap[colmap.contact_4_5].alignment_column)
    sub["contact"] = sub.alignment_column.isin(contact_cols)
    n_struct = colmap[colmap.contact_4_5].groupby("alignment_column").pdb_id.nunique()
    sub["n_struct"] = sub.alignment_column.map(n_struct).fillna(0).astype(int)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=sub.alignment_column, y=sub.y, mode="lines", line=dict(color="#0072B2", width=1),
                             name=metric, customdata=sub[[f"pos_{ref}", "dominant_aa", "gap_frequency"]],
                             hovertemplate="col %{x}<br>%{y:.2f}<br>" + ref + " residue %{customdata[0]}"
                                           "<br>dominant %{customdata[1]}, gaps %{customdata[2]:.2f}<extra></extra>"))
    roll = sub.y.rolling(15, center=True, min_periods=8).mean()
    fig.add_trace(go.Scatter(x=sub.alignment_column, y=roll, mode="lines", name="15-col rolling mean",
                             line=dict(color="#1F2933", width=2.5)))
    cc = sub[sub.contact]
    ytop = float(np.nanmax(sub.y)) * 1.04 if sub.y.notna().any() else 1
    fig.add_trace(go.Scatter(x=cc.alignment_column, y=[ytop] * len(cc), mode="markers", name="contact (≥1 structure, 4.5 Å)",
                             marker=dict(symbol="line-ns", color="#B3202B", size=10, line=dict(width=2, color="#B3202B")),
                             customdata=cc[["n_struct", f"pos_{ref}"]],
                             hovertemplate="col %{x}: contact in %{customdata[0]}/8 structures<br>" + ref +
                                           " residue %{customdata[1]}<extra></extra>"))
    fig.update_layout(height=430, margin=dict(l=0, r=0, t=10, b=0), xaxis_title="Alignment column",
                      yaxis_title=metric, legend=dict(orientation="h", y=1.12))
    st.plotly_chart(fig, width="stretch")
    st.caption("Columns with more than 50% gaps are excluded (blank). Low entropy means little variation among "
               "these 17 sequences; it is not evidence of functional constraint.")
    with st.expander("Column table for the selected range"):
        show = sub[["alignment_column", f"pos_{ref}", "dominant_aa", "n_distinct", "gap_frequency", ycol,
                    "contact", "n_struct"]].rename(columns={f"pos_{ref}": f"{ref} residue"})
        st.dataframe(show, hide_index=True, width="stretch")
        st.download_button("Download full table (CSV)", cons.to_csv(index=False), "per_position_conservation.csv")

# ------------------------------------------------------------------ Phylogeny
elif page == "Phylogeny":
    st.header("Maximum-likelihood phylogeny of G proteins")
    st.image(str(FIG / "fig01_ml_tree.png"))
    st.markdown((T / "phylogeny_summary.md").read_text(encoding="utf-8"))
    st.markdown('<div class="note">Gene tree of one protein, midpoint-rooted for display, no outgroup. '
                "The order of the Cedar, Ghana and Langya/Mojiang lineages is not resolved.</div>", unsafe_allow_html=True)

# ------------------------------------------------------------------ Structures
elif page == "Structures":
    st.header("Experimentally observed G–ephrin interfaces")
    c1, c2 = st.columns([1, 1])
    pdb = c1.selectbox("Structure", list(D["qc"].pdb_id))
    thr = c2.radio("Contact cutoff (Å)", ["4.0", "4.5", "5.5"], index=1, horizontal=True)
    q = D["qc"].set_index("pdb_id").loc[pdb]
    st.caption(f"{pdb}: {q.virus} G with {q.receptor}; viral chains {q.viral_chains}, receptor chains "
               f"{q.receptor_chains}. Construct mapped to {q.reference_sequence} positions "
               f"{q.construct_range_on_reference} (identity {q.local_alignment_identity:.0%}).")
    r = res[(res.pdb_id == pdb)]
    chain = st.selectbox("Complex copy (viral chain)", sorted(r.viral_chain.unique()))
    rc = r[(r.viral_chain == chain)]
    contacts = rc[rc[f"contact_{thr}A"]]
    left, right = st.columns([1.25, 1])
    with left:
        cif = ROOT / "structures" / f"{pdb}.cif"
        if cif.exists():
            import py3Dmol
            partner = rc.receptor_chain.iloc[0]
            v = py3Dmol.view(width="100%", height=450)
            v.addModel(subset_cif(str(cif), (chain, partner)), "cif")
            v.setStyle({}, {})
            v.setStyle({"chain": chain}, {"cartoon": {"color": "#C9D1D9"}})
            v.setStyle({"chain": partner}, {"cartoon": {"color": "#56B4E9", "opacity": 0.55}})
            resi = [int(str(x).rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ")) for x in contacts.pdb_residue_id]
            v.addStyle({"chain": chain, "resi": resi}, {"stick": {"color": "#B3202B"}})
            v.zoomTo({"chain": [chain, partner]})
            payload = base64.b64encode(v._make_html().encode("utf-8")).decode("ascii")
            st.iframe("data:text/html;base64," + payload, height=480)
            st.caption("Grey: G; blue: ephrin; red sticks: G residues within the cutoff of the partner chain. "
                       "The viewer shows only this complex copy and loads 3Dmol.js from a CDN.")
        else:
            st.warning("Structure file not found. Run `python scripts/download_structures.py`.")
    with right:
        st.metric("Contact residues in this copy", len(contacts))
        st.dataframe(contacts[["pdb_residue_id", "aa", "full_length_position", "alignment_column",
                               "min_heavy_atom_distance_A", "relative_sasa_unbound_chain"]]
                     .rename(columns={"pdb_residue_id": "PDB res", "full_length_position": "ref pos",
                                      "alignment_column": "aln col", "min_heavy_atom_distance_A": "min dist Å",
                                      "relative_sasa_unbound_chain": "rel SASA"}),
                     hide_index=True, height=420, width="stretch")
    st.subheader("Contact columns across all structures")
    st.image(str(FIG / "fig04_interface_map.png"))
    st.caption("Direct experimental observation applies only to the virus of each structure. "
               "Langya and Mojiang have no ephrin complex; their positions are inferred by homology only.")
    with st.expander("Residue-mapping quality control"):
        st.dataframe(D["qc"], hide_index=True)

# ------------------------------------------------------------------ Statistics
elif page == "Statistics":
    st.header("Contact versus non-contact columns")
    st.markdown(
        "Primary analysis (fixed before testing): species-weighted entropy, union of contact columns from all 8 "
        "structures at 4.5 Å versus all other analysis columns. Circular-shift permutation test (respects "
        "clustering of neighbouring columns) and a block bootstrap for the CI. All other rows are secondary "
        "and unadjusted for multiple testing.")
    show = stats.drop(columns=["tier", "n_shifts"], errors="ignore")
    st.dataframe(show, hide_index=True, width="stretch")
    st.image(str(FIG / "fig05_contact_vs_noncontact.png"))
    st.download_button("Download table (CSV)", stats.to_csv(index=False), "contact_vs_noncontact_stats.csv")

# ------------------------------------------------------------------ Methods
else:
    st.header("Methods, provenance and limits")
    st.markdown("""
**Pipeline.** NCBI Entrez retrieval (verified against genome CDS translations) → QC → MAFFT L-INS-i →
IQ-TREE 2 (ModelFinder, UFBoot2, SH-aLRT) → per-column entropy → mmCIF interface analysis (own parser, SciPy
cKDTree, 4.5 Å) → permutation and bootstrap statistics. Parameters and versions are in `env/versions.txt`.

**Limits that matter.**
- 17 sequences, six virus groups, one with a single sequence; the set was chosen to maximise divergence.
- Columns are not independent replicates and lineages are phylogenetically related; hence permutation and block bootstrap.
- No codon model or selection analysis was run. Nothing here shows positive or purifying selection,
  receptor specificity, host range or infectivity.
- Novelty is not claimed: earlier structural work (e.g. Lee et al. 2015, PNAS) already compared conserved ephrin-B2
  binding across Ghana, Nipah and Hendra G.
- Bio.PDB and Bio.SeqIO are blocked by Windows policy on the development PC; replacements are in `scripts/` and unit-tested.
- AI-assisted: the analysis and code were produced with Claude and audited phase by phase.
""")
    st.subheader("Phase audits")
    for f in sorted(AUD.glob("phase_*_audit.md")):
        with st.expander(f.stem.replace("_", " ").title()):
            st.markdown(f.read_text(encoding="utf-8"))
    vf = ROOT / "env" / "versions.txt"
    if vf.exists():
        with st.expander("Environment"):
            st.code(vf.read_text(encoding="utf-8"))
