"""Stage C - protein multiple sequence alignment of the curated henipavirus G proteins.

Primary alignment : MAFFT L-INS-i  (--localpair --maxiterate 1000), suited to sequences with
                    conserved domains separated by variable regions.
Sensitivity check : MAFFT --auto. Column-level agreement between the two is reported because
                    later statistics depend on alignment columns.

Only viral G proteins are aligned; host ephrins are never added to this alignment.

Outputs
  data/curated/g_alignment.fasta           primary alignment
  data/curated/g_alignment_auto.fasta      sensitivity alignment
  results/tables/alignment_stats.csv       per-sequence coverage / gap statistics
  results/tables/pairwise_identity.csv     pairwise identity matrix (standard residues only)
  results/tables/alignment_summary.md      human-readable summary
  results/figures/fig02a_alignment_overview.(png|pdf)   alignment visualisation
  results/figures/fig02b_sequence_logo.(png|pdf)        sequence logo
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

import style
from fasta_io import read_fasta
from msa_utils import (AMINO_ACIDS, column_consensus, gap_fraction, pairwise_identity,
                       read_alignment, residue_counts, shannon_entropy)
from tools import run_mafft

ROOT = Path(__file__).resolve().parents[1]
CURATED = ROOT / "data" / "curated"
META = ROOT / "data" / "metadata"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
LOGS = ROOT / "results" / "logs"

GROUPS = {  # physico-chemical classes for the overview colouring
    "hydrophobic": "AVILMFWC", "polar": "STNQ", "positive": "KRH", "negative": "DE",
    "special": "GPY",
}
CLASS_COLOURS = {"hydrophobic": "#4C78A8", "polar": "#72B7B2", "positive": "#E45756",
                 "negative": "#F2A541", "special": "#9D7BB5", "gap": "#FFFFFF"}


def main() -> int:
    for d in (TABLES, FIGS, LOGS):
        d.mkdir(parents=True, exist_ok=True)
    style.apply()

    src = CURATED / "g_proteins_curated.fasta"
    primary, alt = CURATED / "g_alignment.fasta", CURATED / "g_alignment_auto.fasta"
    run_mafft(src, primary, ["--localpair", "--maxiterate", "1000", "--thread", "4", "--quiet"],
              LOGS / "mafft_linsi.log")
    run_mafft(src, alt, ["--auto", "--thread", "4", "--quiet"], LOGS / "mafft_auto.log")

    ids, seqs = read_alignment(primary)
    ids_alt, seqs_alt = read_alignment(alt)
    originals = {i: s for i, _, s in read_fasta(src)}
    n, length = len(seqs), len(seqs[0])

    # integrity: removing gaps must give back exactly the curated input
    for i, s in zip(ids, seqs):
        if s.replace("-", "") != originals[i]:
            raise SystemExit(f"Alignment altered the residues of {i}")
    print(f"{n} sequences x {length} columns; residues of every sequence verified against input")

    manifest = pd.read_csv(META / "master_manifest.csv").set_index("seq_id")
    species = [manifest.loc[i, "species"] for i in ids]
    gaps = gap_fraction(seqs)
    counts = residue_counts(seqs)

    # --- per-sequence statistics ---
    rows = []
    for i, s, sp in zip(ids, seqs, species):
        residues = len(s.replace("-", ""))
        first = next(c for c, ch in enumerate(s) if ch != "-")
        last = max(c for c, ch in enumerate(s) if ch != "-")
        internal_gaps = s[first:last + 1].count("-")
        rows.append({"seq_id": i, "species": sp, "residues": residues, "alignment_columns": length,
                     "first_residue_column": first + 1, "last_residue_column": last + 1,
                     "internal_gap_characters": internal_gaps,
                     "coverage_of_alignment": round(residues / length, 4)})
    pd.DataFrame(rows).to_csv(TABLES / "alignment_stats.csv", index=False)

    # --- pairwise identity ---
    ident = np.array([[pairwise_identity(a, b) for b in seqs] for a in seqs])
    pd.DataFrame(ident, index=ids, columns=ids).round(4).to_csv(TABLES / "pairwise_identity.csv")

    def mean_between(sa: str, sb: str) -> float:
        idx_a = [k for k, s in enumerate(species) if s == sa]
        idx_b = [k for k, s in enumerate(species) if s == sb]
        vals = [ident[a, b] for a in idx_a for b in idx_b if a != b]
        return float(np.mean(vals)) if vals else float("nan")

    # --- agreement of the two alignments (column signatures) ---
    def column_pairs(sq: list[str]) -> set[tuple[int, int, int]]:
        """(sequence index, residue index, group id) co-column signature: residue k of seq i
        sits in the same column as residue m of seq j."""
        pos = []
        for s in sq:
            r, p = 0, {}
            for c, ch in enumerate(s):
                if ch != "-":
                    r += 1
                    p[c] = r
            pos.append(p)
        pairs = set()
        for a in range(len(sq)):
            for b in range(a + 1, len(sq)):
                for c, ra in pos[a].items():
                    rb = pos[b].get(c)
                    if rb is not None:
                        pairs.add((a * 1000 + b, ra, rb))
        return pairs
    ids_to_idx = {i: k for k, i in enumerate(ids_alt)}
    seqs_alt_ordered = [seqs_alt[ids_to_idx[i]] for i in ids]
    p1, p2 = column_pairs(seqs), column_pairs(seqs_alt_ordered)
    agreement = len(p1 & p2) / len(p1 | p2)

    consensus = [column_consensus(counts[c]) for c in range(length)]
    ent = np.array([shannon_entropy(counts[c]) for c in range(length)])
    fully_conserved = int(sum(1 for (aa, f), g in zip(consensus, gaps) if g == 0 and f == 1.0))
    gap_free = int((gaps == 0).sum())
    mostly_gaps = int((gaps > 0.5).sum())
    per_species_ident = {sp: np.nanmean([ident[a, b] for a in range(n) for b in range(n)
                                         if a != b and species[a] == sp and species[b] == sp])
                         for sp in style.SPECIES_ORDER if species.count(sp) > 1}

    summary = [
        "# Alignment summary", "",
        "Tool: MAFFT v7.526, L-INS-i (`--localpair --maxiterate 1000`). Sensitivity: `--auto`.", "",
        f"- Sequences: {n}; alignment columns: {length}",
        f"- Gap-free columns: {gap_free} ({gap_free / length:.1%}); columns with >50% gaps: {mostly_gaps}",
        f"- Fully conserved gap-free columns (all {n} sequences identical): {fully_conserved}",
        f"- Residues of every sequence verified identical to the curated input after removing gaps",
        f"- Pairwise co-column agreement between L-INS-i and --auto alignments (Jaccard): {agreement:.3f}",
        "", "## Mean pairwise identity within species (standard residues, gap columns excluded)", ""]
    summary += [f"- {sp}: {v:.1%}" for sp, v in per_species_ident.items()]
    summary += ["", "## Mean pairwise identity between species", ""]
    for i, a in enumerate(style.SPECIES_ORDER):
        for b in style.SPECIES_ORDER[i + 1:]:
            summary.append(f"- {a} vs {b}: {mean_between(a, b):.1%}")
    (TABLES / "alignment_summary.md").write_text("\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(summary))

    # --- figure: alignment overview ---
    cls_index = {"gap": 0}
    for k, (name, members) in enumerate(GROUPS.items(), start=1):
        cls_index[name] = k
    aa_class = {aa: cls_index[name] for name, members in GROUPS.items() for aa in members}
    mat = np.array([[aa_class.get(ch, 0) for ch in s] for s in seqs])
    cmap = ListedColormap([CLASS_COLOURS[k] for k in ["gap", *GROUPS.keys()]])

    fig = plt.figure(figsize=(11, 6.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[n, 3.2], width_ratios=[0.025, 1], hspace=0.06, wspace=0.01)
    ax_strip = fig.add_subplot(gs[0, 0])
    ax = fig.add_subplot(gs[0, 1])
    ax_cons = fig.add_subplot(gs[1, 1], sharex=ax)
    ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=len(GROUPS), interpolation="nearest")
    ax.set_yticks(range(n)); ax.set_yticklabels(ids, fontsize=7)
    ax.tick_params(axis="x", labelbottom=False, length=0)
    strip = np.array([[style.SPECIES_ORDER.index(sp)] for sp in species])
    ax_strip.imshow(strip, aspect="auto", cmap=ListedColormap([style.SPECIES_COLOURS[s] for s in style.SPECIES_ORDER]),
                    vmin=0, vmax=5)
    ax_strip.axis("off")
    cons_frac = np.array([f if f == f else 0 for _, f in consensus]) * (1 - gaps)
    ax_cons.fill_between(range(length), cons_frac, step="mid", color=style.INK, lw=0)
    ax_cons.set_ylim(0, 1); ax_cons.set_ylabel("Consensus\nfrequency")
    ax_cons.set_xlabel("Alignment column (L-INS-i)"); ax_cons.set_xlim(0, length)
    handles = [plt.Rectangle((0, 0), 1, 1, color=CLASS_COLOURS[k]) for k in GROUPS]
    ax.legend(handles, list(GROUPS), ncol=5, loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=7.5)
    fig.suptitle("Figure 2a. Multiple sequence alignment of henipavirus G proteins", y=1.02,
                 fontsize=11, fontweight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"fig02a_alignment_overview.{ext}")
    plt.close(fig)

    # --- figure: sequence logo (information content, scaled by non-gap fraction) ---
    import logomaker
    freq = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1)
    ic = np.array([np.log2(20) - shannon_entropy(counts[c]) if counts[c].sum() else 0 for c in range(length)])
    heights = pd.DataFrame(freq * (ic * (1 - gaps))[:, None], columns=list(AMINO_ACIDS))
    block = 110
    n_blocks = int(np.ceil(length / block))
    colours = {aa: next(CLASS_COLOURS[k] for k, m in GROUPS.items() if aa in m) for aa in AMINO_ACIDS}
    fig, axes = plt.subplots(n_blocks, 1, figsize=(12, 1.5 * n_blocks), sharey=True)
    for b, a in enumerate(np.atleast_1d(axes)):
        sl = heights.iloc[b * block:(b + 1) * block]
        logomaker.Logo(sl, ax=a, color_scheme=colours, show_spines=False)
        a.set_xlim(b * block - 0.5, min((b + 1) * block, length) - 0.5)
        a.set_ylim(0, np.log2(20))
        a.set_ylabel("bits", fontsize=8)
        a.set_xticks(range(b * block, min((b + 1) * block, length), 10))
        a.set_xticklabels([str(x + 1) for x in range(b * block, min((b + 1) * block, length), 10)], fontsize=7)
    fig.suptitle("Figure 2b. Sequence logo of the G protein alignment (bits; height scaled by non-gap fraction)",
                 fontsize=11, fontweight="bold", y=1.0)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"fig02b_sequence_logo.{ext}")
    plt.close(fig)
    print("figures written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
