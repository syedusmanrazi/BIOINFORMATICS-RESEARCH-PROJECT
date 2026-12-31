"""Alignment helpers shared by the alignment, conservation and statistics stages."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import numpy as np

from fasta_io import read_fasta

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
AMBIGUOUS = set("XBZJUO*")


def read_alignment(path: str | Path) -> tuple[list[str], list[str]]:
    """Return (ids, aligned sequences), checking all rows have equal length."""
    ids, seqs = [], []
    for ident, _, seq in read_fasta(path):
        ids.append(ident)
        seqs.append(seq.upper())
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError(f"{path}: alignment rows have unequal lengths {sorted(lengths)}")
    return ids, seqs


def residue_counts(seqs: list[str]) -> np.ndarray:
    """(n_columns, 20) matrix of standard amino-acid counts. Gaps and ambiguity codes are
    not counted as residues (they are tracked separately by gap_fraction)."""
    n_cols = len(seqs[0])
    counts = np.zeros((n_cols, len(AMINO_ACIDS)), dtype=int)
    index = {aa: i for i, aa in enumerate(AMINO_ACIDS)}
    for seq in seqs:
        for col, ch in enumerate(seq):
            i = index.get(ch)
            if i is not None:
                counts[col, i] += 1
    return counts


def gap_fraction(seqs: list[str]) -> np.ndarray:
    n = len(seqs)
    return np.array([sum(s[c] == "-" for s in seqs) / n for c in range(len(seqs[0]))])


def pairwise_identity(a: str, b: str) -> float:
    """Identity over columns where both rows hold a standard residue (no gap, no ambiguity)."""
    pairs = [(x, y) for x, y in zip(a, b) if x in AMINO_ACIDS and y in AMINO_ACIDS]
    if not pairs:
        return float("nan")
    return sum(x == y for x, y in pairs) / len(pairs)


def shannon_entropy(counts_row: np.ndarray) -> float:
    """H = -sum(p_i log2 p_i) over the residues observed in the column (0 if none)."""
    total = counts_row.sum()
    if total == 0:
        return float("nan")
    p = counts_row[counts_row > 0] / total
    return float(-(p * np.log2(p)).sum())


def column_consensus(counts_row: np.ndarray) -> tuple[str, float]:
    total = counts_row.sum()
    if total == 0:
        return "-", float("nan")
    i = int(counts_row.argmax())
    return AMINO_ACIDS[i], counts_row[i] / total


def ungapped_to_column(aligned_seq: str) -> dict[int, int]:
    """Map 1-based ungapped residue position -> 0-based alignment column."""
    mapping, pos = {}, 0
    for col, ch in enumerate(aligned_seq):
        if ch != "-":
            pos += 1
            mapping[pos] = col
    return mapping


def column_to_ungapped(aligned_seq: str) -> dict[int, int]:
    """Map 0-based alignment column -> 1-based ungapped position (residue columns only)."""
    return {col: pos for pos, col in ungapped_to_column(aligned_seq).items()}


def residue_counter(seqs: list[str], col: int) -> Counter:
    return Counter(s[col] for s in seqs)
