"""Stage G - are ephrin-contact columns of G less variable than the rest of the protein?

PRE-SPECIFIED PRIMARY ANALYSIS (fixed in this docstring before the tests were run)
  Response     species-weighted Shannon entropy per alignment column (primary alignment)
  Contact set  alignment columns with >=1 residue within 4.5 A of ephrin in >=1 of the 8
               structures (union over structures and copies; copies are not replicates)
  Comparison   contact columns vs all other analysis columns (gap frequency <= 0.5)
  Statistic    difference in mean entropy (contact - non-contact); negative = contact conserved
  Inference    circular-shift permutation of the contact labels along the alignment. Shifting
               preserves the clustering of contact columns, so it respects the spatial
               autocorrelation of neighbouring columns that a free label shuffle ignores.
               Exact over all 672 shifts. One-sided p (contact lower) with add-one correction.
  Uncertainty  block bootstrap (blocks of 10 columns, 5000 resamples, seed 20261231) 95% CI.

Everything else is SECONDARY / sensitivity and is reported as such, with no multiplicity
adjustment: per virus group, 4.0 and 5.5 A cutoffs, the MAFFT --auto alignment, leaving each
virus group out of the conservation calculation, dominant-residue frequency, and two controls:
  head-domain control   contact columns vs non-contact columns inside the span of the contact
                        columns (the G stalk is variable and is not a fair comparison)
  surface control       contact columns vs non-contact columns that are surface-exposed
                        (median relative SASA >= 0.2) in a structure

Limits: 6 virus groups (one sequence for Ghana); columns are not independent replicates and
the six lineages are phylogenetically related; the sample was chosen to maximise divergence;
conservation across these sequences is not evidence of selection or of receptor specificity.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import style
from conservation_g import GAP_CUTOFF, metrics, weighted_counts
from msa_utils import gap_fraction, read_alignment, ungapped_to_column

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = 20261231
BLOCK, N_BOOT = 10, 5000
REF = {"Nipah": "Nipah_01", "Hendra": "Hendra_01", "Cedar": "Cedar_01", "Ghana": "Ghana_01"}


def load_alignment(path: Path, manifest: pd.DataFrame):
    ids, seqs = read_alignment(path)
    species = np.array([manifest.loc[i, "species"] for i in ids])
    return ids, seqs, species


def entropy_dominant(seqs, species, drop: str | None = None):
    w = np.array([0.0 if sp == drop else 1.0 / (species == sp).sum() for sp in species])
    m = metrics(weighted_counts(seqs, w))
    return m["entropy"], m["dominant"]


def perm_p(values: np.ndarray, labels: np.ndarray, valid: np.ndarray, min_n: int = 10):
    """Circular-shift permutation; returns observed diff, p (contact lower), n_shifts_used."""
    def diff(lab):
        a = values[lab & valid]
        b = values[~lab & valid]
        if len(a) < min_n or len(b) < min_n:
            return np.nan
        return a.mean() - b.mean()

    obs = diff(labels)
    null = np.array([diff(np.roll(labels, s)) for s in range(len(labels))])
    null = null[~np.isnan(null)]
    p = (1 + np.sum(null <= obs)) / (1 + len(null))
    return obs, p, len(null)


def boot_ci(values: np.ndarray, labels: np.ndarray, valid: np.ndarray, rng):
    idx = np.where(valid)[0]
    blocks = [idx[(idx // BLOCK) == b] for b in np.unique(idx // BLOCK)]
    diffs = []
    for _ in range(N_BOOT):
        pick = np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))])
        a, b = values[pick][labels[pick]], values[pick][~labels[pick]]
        if len(a) >= 5 and len(b) >= 5:
            diffs.append(a.mean() - b.mean())
    return tuple(np.percentile(diffs, [2.5, 97.5]))


def run_row(name, values, labels, valid, rng, **extra):
    obs, p, n = perm_p(values, labels, valid)
    lo, hi = boot_ci(values, labels, valid, rng)
    a, b = values[labels & valid], values[~labels & valid]
    return {"analysis": name, "n_contact_columns": int((labels & valid).sum()),
            "n_comparison_columns": int((~labels & valid).sum()),
            "mean_contact": round(a.mean(), 3), "mean_comparison": round(b.mean(), 3),
            "difference": round(obs, 3), "boot95_low": round(lo, 3), "boot95_high": round(hi, 3),
            "perm_p_one_sided": round(p, 4), "n_shifts": n, **extra}


def main() -> int:
    style.apply()
    rng = np.random.default_rng(SEED)
    manifest = pd.read_csv(ROOT / "data" / "metadata" / "master_manifest.csv").set_index("seq_id")
    res = pd.read_csv(TABLES / "interface_residues_all.csv")
    colmap = pd.read_csv(TABLES / "column_interface_map.csv")

    ids, seqs, species = load_alignment(ROOT / "data" / "curated" / "g_alignment.fasta", manifest)
    n = len(seqs[0])
    gaps = gap_fraction(seqs)
    analysis = gaps <= GAP_CUTOFF
    ent, dom = entropy_dominant(seqs, species)

    def contact_cols(sub: pd.DataFrame, thr: str) -> np.ndarray:
        lab = np.zeros(n, dtype=bool)
        cols = sub[sub[f"contact_{thr}A"] & (sub.alignment_column != "")].alignment_column.astype(int)
        lab[cols.values - 1] = True
        return lab

    all_c = contact_cols(res, "4.5")
    head = np.zeros(n, dtype=bool)
    head[np.where(all_c)[0].min(): np.where(all_c)[0].max() + 1] = True

    rows = []
    # ---- primary
    rows.append(run_row("PRIMARY: union of 8 structures, 4.5 A, vs all other analysis columns, entropy",
                        ent, all_c, analysis, rng, tier="primary"))
    # ---- controls
    rows.append(run_row("control: vs non-contact columns inside the contact span (head domain)",
                        ent, all_c, analysis & head, rng, tier="secondary"))
    surf = colmap.groupby("alignment_column").median_rsa.median()
    obs_nc = colmap[~colmap.contact_4_5].alignment_column.unique()
    surf_cols = {c for c in obs_nc if surf.get(c, 0) >= 0.2}
    surf_mask = np.zeros(n, dtype=bool)
    for c in surf_cols:
        surf_mask[c - 1] = True
    rows.append(run_row("control: vs exposed non-contact columns (median RSA >= 0.2)",
                        ent, all_c, analysis & (surf_mask | all_c), rng, tier="secondary"))
    # ---- response variants
    rows.append(run_row("response: dominant-residue frequency (positive = contact more conserved)",
                        -dom, all_c, analysis, rng, tier="secondary"))
    unw_ent = metrics(weighted_counts(seqs, np.ones(len(ids))))["entropy"]
    rows.append(run_row("response: unweighted entropy", unw_ent, all_c, analysis, rng, tier="secondary"))
    # ---- thresholds
    for thr in ("4.0", "5.5"):
        rows.append(run_row(f"sensitivity: cutoff {thr} A", ent, contact_cols(res, thr), analysis, rng, tier="secondary"))
    # ---- per virus group / receptor
    for virus in ["Nipah", "Hendra", "Cedar", "Ghana"]:
        sub = res[res.virus == virus]
        rows.append(run_row(f"per virus: {virus} structures only", ent, contact_cols(sub, "4.5"), analysis, rng, tier="secondary"))
    for rec in ["ephrin-B2", "ephrin-B3", "ephrin-B1"]:
        rows.append(run_row(f"per receptor: {rec} complexes only", ent, contact_cols(res[res.receptor == rec], "4.5"),
                            analysis, rng, tier="secondary"))
    # ---- leave one virus group out of the conservation measure
    for sp in ["Nipah", "Hendra", "Cedar", "Ghana", "Langya", "Mojiang"]:
        e2, _ = entropy_dominant(seqs, species, drop=sp)
        rows.append(run_row(f"leave-out: {sp} excluded from entropy", e2, all_c, analysis, rng, tier="secondary"))
    # ---- alternative alignment (MAFFT --auto): re-map contacts through reference positions
    ids2, seqs2, sp2 = load_alignment(ROOT / "data" / "curated" / "g_alignment_auto.fasta", manifest)
    n2 = len(seqs2[0])
    an2 = gap_fraction(seqs2) <= GAP_CUTOFF
    ent2, _ = entropy_dominant(seqs2, sp2)
    lab2 = np.zeros(n2, dtype=bool)
    for virus, ref in REF.items():
        col_of = ungapped_to_column(seqs2[ids2.index(ref)])
        pos = res[(res.virus == virus) & res["contact_4.5A"] & (res.full_length_position != "")].full_length_position
        for p_ in pos.astype(int).unique():
            lab2[col_of[p_]] = True
    rows.append(run_row("sensitivity: MAFFT --auto alignment", ent2, lab2, an2, rng, tier="secondary"))

    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "contact_vs_noncontact_stats.csv", index=False)
    pd.set_option("display.width", 250, "display.max_colwidth", 80)
    print(out[["analysis", "n_contact_columns", "n_comparison_columns", "mean_contact", "mean_comparison",
               "difference", "boot95_low", "boot95_high", "perm_p_one_sided"]].to_string(index=False))

    # naive free-shuffle comparison, reported only to show why it is not used
    free = np.array([ent[analysis][rng.permutation(analysis.sum())[: int((all_c & analysis).sum())]].mean()
                     - 0 for _ in range(1)])
    a_idx = np.where(analysis)[0]
    shuf = []
    k = int((all_c & analysis).sum())
    for _ in range(5000):
        pick = rng.permutation(a_idx)
        shuf.append(ent[pick[:k]].mean() - ent[pick[k:]].mean())
    obs = ent[all_c & analysis].mean() - ent[~all_c & analysis].mean()
    p_free = (1 + np.sum(np.array(shuf) <= obs)) / (1 + len(shuf))
    print(f"\nnaive free-shuffle p (not used for inference; ignores column autocorrelation): {p_free:.4f}")

    # ---- Figure 5
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), gridspec_kw={"width_ratios": [1.1, 1]})
    ax = axes[0]
    groups = [("Contact\n(union, 4.5 A)", ent[all_c & analysis], style.CONTACT),
              ("Exposed\nnon-contact", ent[analysis & surf_mask & ~all_c], style.NONCONTACT),
              ("Non-contact\nin head span", ent[analysis & head & ~all_c], style.NONCONTACT),
              ("All other\nanalysis columns", ent[analysis & ~all_c], style.NONCONTACT)]
    for i, (lab, vals, colr) in enumerate(groups):
        jitter = rng.uniform(-0.18, 0.18, len(vals))
        ax.scatter(np.full(len(vals), i) + jitter, vals, s=9, color=colr, alpha=0.45, lw=0)
        ax.hlines(vals.mean(), i - 0.3, i + 0.3, color=style.INK, lw=2)
        ax.text(i, 2.62, f"n={len(vals)}", ha="center", fontsize=7.5, color=style.MUTED)
    ax.set_xticks(range(4)); ax.set_xticklabels([g[0] for g in groups], fontsize=8)
    ax.set_ylabel("Species-weighted entropy (bits)"); ax.set_ylim(-0.05, 2.75)
    ax.set_title("A. Column variability by group (bar = mean)", loc="left", fontsize=9.5)

    ax = axes[1]
    sel = out[out.analysis.str.startswith(("PRIMARY", "control", "per virus", "sensitivity: cutoff", "sensitivity: MAFFT"))]
    ypos = np.arange(len(sel))[::-1]
    ax.errorbar(sel["difference"], ypos, xerr=[sel["difference"] - sel.boot95_low, sel.boot95_high - sel["difference"]],
                fmt="o", color=style.INK, ecolor=style.MUTED, capsize=2.5, ms=4)
    ax.axvline(0, color=style.CONTACT, lw=1, ls="--")
    labels = [a.replace("PRIMARY: union of 8 structures, 4.5 A, vs all other analysis columns, entropy", "PRIMARY: union vs rest")
               .replace("control: vs non-contact columns inside the contact span (head domain)", "vs head-domain columns")
               .replace("control: vs exposed non-contact columns (median RSA >= 0.2)", "vs exposed non-contact")
               .replace("per virus: ", "").replace(" structures only", "").replace("sensitivity: ", "")
              for a in sel.analysis]
    ax.set_yticks(ypos); ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xlabel("Mean entropy difference, contact - comparison (bits)\n(95% block-bootstrap CI)")
    ax.set_title("B. Effect size and sensitivity", loc="left", fontsize=9.5)
    fig.suptitle("Figure 5. Ephrin-contact columns versus other columns of the G alignment", x=0.01, ha="left",
                 fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for e in ("png", "pdf"):
        fig.savefig(FIGS / f"fig05_contact_vs_noncontact.{e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
