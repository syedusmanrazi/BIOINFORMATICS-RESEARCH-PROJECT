"""Minimal FASTA reader/writer (Bio.SeqIO is unavailable on this host; see ncbi_utils.py)."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Iterator


def read_fasta(path: str | Path) -> Iterator[tuple[str, str, str]]:
    """Yield (identifier, description, sequence). Identifier is the first header token."""
    header: str | None = None
    chunks: list[str] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield _split(header, chunks)
                header, chunks = line[1:], []
            elif line.strip():
                chunks.append(line.strip())
    if header is not None:
        yield _split(header, chunks)


def _split(header: str, chunks: list[str]) -> tuple[str, str, str]:
    ident, _, desc = header.partition(" ")
    return ident, desc, "".join(chunks)


def write_fasta(path: str | Path, records: Iterable[tuple[str, str, str]], width: int = 60) -> int:
    """Write (identifier, description, sequence) tuples; returns the record count."""
    count = 0
    with Path(path).open("w", encoding="utf-8", newline="\n") as handle:
        for ident, desc, seq in records:
            handle.write(f">{ident}{(' ' + desc) if desc else ''}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i:i + width] + "\n")
            count += 1
    return count
