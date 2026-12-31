"""Shared visual identity for every figure, the dashboard and the poster.

Colours are the Okabe-Ito colour-blind-safe set, one per virus group, used identically in
trees, heatmaps, alignment strips and the dashboard so a colour always means the same virus.
"""

from __future__ import annotations

import matplotlib as mpl

SPECIES_ORDER = ["Nipah", "Hendra", "Cedar", "Ghana", "Langya", "Mojiang"]
SPECIES_COLOURS = {
    "Nipah": "#0072B2",
    "Hendra": "#D55E00",
    "Cedar": "#009E73",
    "Ghana": "#CC79A7",
    "Langya": "#E69F00",
    "Mojiang": "#56B4E9",
}
INK = "#1F2933"
MUTED = "#6B7785"
CONTACT = "#B3202B"      # experimentally observed receptor-contact positions
NONCONTACT = "#8C99A6"   # structurally comparable non-contact positions


def apply() -> None:
    """Apply the project's Matplotlib defaults (publication-size text, 300 dpi, clean axes)."""
    mpl.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    })
