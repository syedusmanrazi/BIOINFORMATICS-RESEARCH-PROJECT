"""Download the mmCIF files of the ephrin-complex structures from RCSB and record checksums.

Files go to structures/ (git-ignored; this script and structures/structure_files.csv make
them reproducible). Source: https://files.rcsb.org/download/<PDB ID>.cif
"""
from __future__ import annotations

import csv
import datetime as _dt
import hashlib
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "structures"
COMPLEXES = ["2VSM", "3D12", "2VSK", "6PDL", "6P7Y", "6P7S", "4UF7", "6THG"]


def main() -> int:
    OUT.mkdir(exist_ok=True)
    rows = []
    for pdb in COMPLEXES:
        path = OUT / f"{pdb}.cif"
        url = f"https://files.rcsb.org/download/{pdb}.cif"
        for attempt in range(4):
            try:
                r = requests.get(url, timeout=120, headers={"User-Agent": "henipavirus-evolutionary-study"})
                r.raise_for_status()
                break
            except Exception:
                time.sleep(2 ** attempt)
        else:
            raise SystemExit(f"download failed: {url}")
        path.write_bytes(r.content)
        rows.append({"pdb_id": pdb, "url": url, "bytes": len(r.content),
                     "sha256": hashlib.sha256(r.content).hexdigest(),
                     "retrieved_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")})
        print(pdb, len(r.content), "bytes")
        time.sleep(0.3)
    with (OUT / "structure_files.csv").open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
