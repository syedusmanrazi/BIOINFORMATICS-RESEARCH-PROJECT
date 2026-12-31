"""Stage E - per-position conservation of the aligned G proteins.

Definitions (fixed before any structural data were examined)
  residues          standard amino acids in the column; gaps are NOT residues
  gap_frequency     fraction of sequences with '-' in the column
  dominant_freq     frequency of the most common residue among residues in the column
  n_distinct        number of distinct residues in the column
  entropy_bits      H = -sum(p_i * log2 p_i) over the residues observed (max log2(20) = 4.32)
  analysis_column   True if gap_frequency <= 0.5; only these columns enter statistics.
                    Columns with more gaps are mostly terminal/indel regions that do not align
                    reliably, and their conservation is not interpretable.

Two weightings are computed for every metric
  unweighted        every sequence counts once (Nipah 5, Hendra 4, Cedar 2, Ghana 1, Langya 3,
                    Mojiang 2): dominated by the best-sampled viruses
  species_weighted  each species contributes total weight 1, split equally among its
                    sequences. This is the primary measure because conservation *between*
                    henipaviruses is the question, and sample sizes per virus are an artefact
                    of what was sequenced.
Ambiguous residues do not occur in the curated set (verified); if present they would be
ignored like gaps.

Outputs
  results/tables/per_position_conservation.csv
  results/tables/conservation_summary.md
  results/figures/fig03_conservation_profile.(png|pdf)
  results/figures/fig06_conservation_heatmap.(png|pdf)
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

import style
from msa_utils import (AMINO_ACIDS, gap_fraction, pairwise_identity, read_alignment,
                       ungapped_to_column)

ROOT = Path(__file__).resolve().parents[1]
CURATED = ROOT / "data" / "curated"
META = ROOT / "data" / "metadata"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"

GAP_CUTOFF = 0.5
REFERENCES = ["Nipah_01", "Hendra_01", "Cedar_01", "Ghana_01"]


def weighted_counts(seqs: list[str], weights: np.ndarray) -> np.ndarray:
    idx = {aa: i for i, aa in enumerate(AMINO_ACIDS)}
    out = np.zeros((len(seqs[0]), len(AMINO_ACIDS)))
    for s, w in zip(seqs, weights):
        for c, ch in enumerate(s):
            i = idx.get(ch)
            if i is not None:
                out[c, i] += w
    return out


def metrics(counts: np.ndarray) -> dict[str, np.ndarray]:
    total = counts.sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = counts / total[:, None]
        logp = np.where(p > 0, np.log2(p), 0.0)
        entropy = -(p * logp).sum(axis=1)
        dominant = p.max(axis=1)
    entropy[total == 0] = np.nan
    dominant[total == 0] = np.nan
    return {"entropy": entropy, "dominant": dominant,
            "distinct": (counts > 0).sum(axis=1)}


def main() -> int:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)
    style.apply()

    ids, seqs = read_alignment(CURATED / "g_alignment.fasta")
    manifest = pd.read_csv(META / "master_manifest.csv").set_index("seq_id")
    species = np.array([manifest.loc[i, "species"] for i in ids])
    n_cols = len(seqs[0])

    if any(ch in "XBZJUO*" for s in seqs for ch in s):
        raise SystemExit("Ambiguous residues present in curated alignment; QC should have removed them")

    w_unw = np.ones(len(ids))
    w_sp = np.array([1.0 / (species == sp).sum() for sp in species])
    m_unw = metrics(weighted_counts(seqs, w_unw))
    m_sp = metrics(weighted_counts(seqs, w_sp))
    gaps = gap_fraction(seqs)
    n_res = np.array([sum(s[c] != "-" for s in seqs) for c in range(n_cols)])

    df = pd.DataFrame({
        "alignment_column": np.arange(1, n_cols + 1),
        "n_residues": n_res,
        "gap_frequency": gaps.round(4),
        "analysis_column": gaps <= GAP_CUTOFF,
        "n_distinct": m_unw["distinct"],
        "dominant_aa": [AMINO_ACIDS[int(np.argmax(weighted_counts(seqs, w_unw)[c]))] if n_res[c] else "-"
                        for c in range(n_cols)],
        "dominant_freq": m_unw["dominant"].round(4),
        "entropy_bits": m_unw["entropy"].round(4),
        "dominant_freq_species_weighted": m_sp["dominant"].round(4),
        "entropy_bits_species_weighted": m_sp["entropy"].round(4),
    })
    # residue number of each reference sequence in each alignment column (blank where gapped)
    for ref in REFERENCES:
        col_of = ungapped_to_column(seqs[ids.index(ref)])
        pos = {c: p for p, c in col_of.items()}
        df[f"pos_{ref}"] = [pos.get(c, "") for c in range(n_cols)]
    df.to_csv(TABLES / "per_position_conservation.csv", index=False)

    an = df[df.analysis_column]
    fully = int((an.n_distinct == 1).sum())
    sp_fully = int((an.entropy_bits_species_weighted == 0).sum())
    summary = [
        "# Conservation summary", "",
        f"Alignment: {len(ids)} sequences x {n_cols} columns. Analysis columns (gap frequency <= {GAP_CUTOFF}): "
        f"{len(an)} ({len(an) / n_cols:.1%}).", "",
        "Entropy H = -sum(p_i log2 p_i), computed over residues in each column; gaps are excluded from the "
        "frequencies and reported separately as gap_frequency. Maximum possible H is log2(20) = 4.32 bits.", "",
        "| Measure (analysis columns) | Unweighted | Species-weighted |", "|---|---|---|",
        f"| Mean entropy (bits) | {an.entropy_bits.mean():.3f} | {an.entropy_bits_species_weighted.mean():.3f} |",
        f"| Median entropy (bits) | {an.entropy_bits.median():.3f} | {an.entropy_bits_species_weighted.median():.3f} |",
        f"| Mean dominant-residue frequency | {an.dominant_freq.mean():.3f} | {an.dominant_freq_species_weighted.mean():.3f} |",
        f"| Columns with a single residue type | {fully} | {sp_fully} |", "",
        "Low entropy means little variation among these sampled sequences. It is not, by itself, evidence "
        "of functional constraint, purifying selection or receptor-binding function.", ""]
    (TABLES / "conservation_summary.md").write_text("\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(summary))

    # ---------------- Figure 3: profile
    x = df.alignment_column.values
    fig, axes = plt.subplots(3, 1, figsize=(11, 6.4), sharex=True,
                             gridspec_kw={"height_ratios": [1.3, 1.3, 0.35], "hspace": 0.12})
    ent = df.entropy_bits_species_weighted.where(df.analysis_column)
    dom = df.dominant_freq_species_weighted.where(df.analysis_column)
    axes[0].plot(x, dom, color=style.INK, lw=0.8)
    axes[0].set_ylabel("Dominant residue\nfrequency"); axes[0].set_ylim(0, 1.02)
    axes[1].plot(x, ent, color=style.SPECIES_COLOURS["Nipah"], lw=0.8)
    axes[1].set_ylabel("Shannon entropy\n(bits)"); axes[1].set_ylim(0, 2.7)
    roll = pd.Series(ent).rolling(15, center=True, min_periods=8).mean()
    axes[1].plot(x, roll, color=style.INK, lw=1.8, label="15-column rolling mean")
    axes[1].legend(loc="center left", bbox_to_anchor=(1.005, 0.5), fontsize=7.5, frameon=False)
    cmap_path = TABLES / "column_interface_map.csv"
    if cmap_path.exists():  # overlay experimentally observed contact columns (Phase 7 output)
        cc = pd.read_csv(cmap_path)
        cols = sorted(cc[cc.contact_4_5].alignment_column.unique())
        axes[1].plot(cols, np.full(len(cols), 2.62), "|", color=style.CONTACT, ms=7, mew=1.2, label="contact (4.5 A)")
        axes[1].legend(loc="center left", bbox_to_anchor=(1.005, 0.5), fontsize=7.5, frameon=False)
    axes[2].imshow(gaps[None, :], aspect="auto", cmap="Greys", vmin=0, vmax=1, extent=[0.5, n_cols + 0.5, 0, 1])
    axes[2].set_yticks([]); axes[2].set_ylabel("Gaps", rotation=0, ha="right", va="center")
    axes[2].set_xlabel("Alignment column (L-INS-i)")
    for a in axes[:2]:
        for c in np.where(~df.analysis_column.values)[0]:
            a.axvspan(c + 0.5, c + 1.5, color="#E9ECEF", lw=0, zorder=0)
    fig.suptitle("Figure 3. Per-position conservation of henipavirus G proteins "
                 "(species-weighted; grey = >50% gaps, excluded; red ticks = ephrin-contact columns)", x=0.01, ha="left",
                 fontsize=10, fontweight="bold", y=0.96)
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"fig03_conservation_profile.{ext}")
    plt.close(fig)

    # ---------------- Figure 6: windowed identity to the Nipah reference, per sequence
    ref = seqs[ids.index("Nipah_01")]
    win = 12
    starts = list(range(0, n_cols, win))
    ordered = [i for sp in style.SPECIES_ORDER for i in ids if manifest.loc[i, "species"] == sp]
    mat = np.full((len(ordered), len(starts)), np.nan)
    for r, sid in enumerate(ordered):
        s = seqs[ids.index(sid)]
        for k, st in enumerate(starts):
            both = [(a, b) for a, b in zip(ref[st:st + win], s[st:st + win])
                    if a in AMINO_ACIDS and b in AMINO_ACIDS]
            if len(both) >= 4:
                mat[r, k] = sum(a == b for a, b in both) / len(both)
    cmap = LinearSegmentedColormap.from_list("ident", ["#F7F4EA", "#9DB7D5", "#1B4F8A"])
    fig, ax = plt.subplots(figsize=(11, 4.6))
    im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=1, interpolation="nearest",
                   extent=[0.5, n_cols + 0.5, len(ordered) - 0.5, -0.5])
    ax.set_yticks(range(len(ordered)))
    ax.set_yticklabels(ordered, fontsize=7.5)
    for tick, sid in zip(ax.get_yticklabels(), ordered):
        tick.set_color(style.SPECIES_COLOURS[manifest.loc[sid, "species"]])
    ax.set_xlabel("Alignment column (12-column windows)")
    ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01)
    cb.set_label("Identity to Nipah_01 in window")
    ax.set_title("Figure 6. Comparative conservation: windowed identity of each G protein to the Nipah reference "
                 "(blank = fewer than 4 aligned residues)", loc="left", fontsize=9.5)
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"fig06_conservation_heatmap.{ext}")
    plt.close(fig)
    print("figures written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
