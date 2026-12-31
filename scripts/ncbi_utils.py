"""Shared NCBI Entrez helpers: retries, rate limiting, and GenBank/GenPept parsing.

Biopython's Bio.SeqIO and Bio.Align cannot be imported on this machine because Windows
Application Control blocks their compiled extensions (see README, "Known environment
constraint"). Bio.Entrez, Bio.Seq and Bio.GenBank are pure Python and work, so all NCBI
parsing here uses those and a small FASTA reader/writer (scripts/fasta_io.py).
"""

from __future__ import annotations

import time
from io import StringIO
from typing import Any, Callable

from Bio import Entrez, GenBank

Entrez.email = "henipavirus.study.client@example.com"  # generic client identity, not a person
Entrez.tool = "henipavirus-evolutionary-study"

MIN_INTERVAL = 0.4  # seconds; stays under NCBI's 3 requests/s limit without an API key
_last_call = 0.0


def _throttle() -> None:
    global _last_call
    wait = MIN_INTERVAL - (time.monotonic() - _last_call)
    if wait > 0:
        time.sleep(wait)
    _last_call = time.monotonic()


def with_retries(fn: Callable[[], Any], what: str, attempts: int = 5) -> Any:
    last: Exception | None = None
    for attempt in range(attempts):
        try:
            _throttle()
            return fn()
        except Exception as exc:  # HTTP, URL and parse errors all warrant a retry
            last = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"NCBI request failed after {attempts} attempts: {what}") from last


def esearch(db: str, term: str, retmax: int = 5000) -> dict[str, Any]:
    def call() -> dict[str, Any]:
        with Entrez.esearch(db=db, term=term, retmax=retmax) as handle:
            return Entrez.read(handle)
    return with_retries(call, f"esearch {db} {term!r}")


def esummary(db: str, ids: list[str]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for start in range(0, len(ids), 200):
        batch = ids[start:start + 200]

        def call(batch: list[str] = batch) -> list[dict[str, Any]]:
            with Entrez.esummary(db=db, id=",".join(batch)) as handle:
                return list(Entrez.read(handle))
        out.extend(with_retries(call, f"esummary {db} batch {start}"))
    return out


def efetch_text(db: str, ident: str, rettype: str) -> str:
    def call() -> str:
        with Entrez.efetch(db=db, id=ident, rettype=rettype, retmode="text") as handle:
            return handle.read()
    return with_retries(call, f"efetch {db} {ident} {rettype}")


def parse_genbank(text: str) -> list[GenBank.Record.Record]:
    """Parse one or more GenBank/GenPept flat-file records without Bio.SeqIO."""
    return list(GenBank.parse(StringIO(text)))


def feature_qualifiers(feature: Any) -> dict[str, str]:
    """Flatten Bio.GenBank qualifiers to {name: value} with quotes and wrapping removed."""
    flat: dict[str, str] = {}
    for qual in feature.qualifiers:
        key = qual.key.strip("/=").strip()
        flat[key] = " ".join(qual.value.strip('"').split()) if key != "translation" \
            else qual.value.strip('"').replace(" ", "").replace("\n", "")
    return flat
