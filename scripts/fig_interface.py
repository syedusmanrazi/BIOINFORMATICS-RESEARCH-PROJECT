"""Figure 4: experimentally observed ephrin-contact residues of G proteins along the alignment.

One row per structure; a tick marks an alignment column where >=1 copy has a heavy atom within
4.5 A of the ephrin partner. Grey background = columns excluded from conservation statistics.
Rows are direct experimental observations in that structure only; cross-virus agreement of
columns is a property of the alignment (homology), not an experiment on the other viruses.
"""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import style

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"


def main():
    style.apply()
    m = pd.read_csv(T / "column_interface_map.csv")
    cons = pd.read_csv(T / "per_position_conservation.csv")
    order = ["2VSM", "3D12", "2VSK", "6PDL", "6P7Y", "6P7S", "4UF7", "6THG"]
    n = len(cons)
    fig, axes = plt.subplots(len(order) + 1, 1, figsize=(11, 5.6), sharex=True,
                             gridspec_kw={"height_ratios": [1] * len(order) + [1.6], "hspace": 0.25})
    for a in axes:
        for c in np.where(~cons.analysis_column.values)[0]:
            a.axvspan(c + 0.5, c + 1.5, color="#E9ECEF", lw=0, zorder=0)
    for ax, pdb in zip(axes, order):
        g = m[(m.pdb_id == pdb) & m.contact_4_5]
        virus, rec = g.virus.iloc[0], g.receptor.iloc[0]
        ax.vlines(g.alignment_column, 0, 1, color=style.SPECIES_COLOURS[virus], lw=1.1)
        ax.set_yticks([]); ax.set_ylim(0, 1)
        ax.set_ylabel(f"{pdb}\n{virus}/{rec.replace('ephrin-','')}", rotation=0, ha="right", va="center", fontsize=7)
        for s in ("left", "right", "top"): ax.spines[s].set_visible(False)
    sup = m[m.contact_4_5].groupby("alignment_column").pdb_id.nunique().reindex(range(1, n + 1), fill_value=0)
    axes[-1].bar(sup.index, sup.values, width=1.0, color=style.INK)
    axes[-1].set_ylabel("Structures with\ncontact (of 8)", fontsize=7.5)
    axes[-1].set_xlabel("Alignment column (L-INS-i)")
    fig.suptitle("Figure 4. Experimentally observed G residues within 4.5 A of ephrin (heavy atoms), mapped to the "
                 "alignment; grey = columns with >50% gaps", x=0.01, ha="left", fontsize=9.5, fontweight="bold", y=0.97)
    for e in ("png", "pdf"):
        fig.savefig(ROOT / "results" / "figures" / f"fig04_interface_map.{e}")


if __name__ == "__main__":
    main()
