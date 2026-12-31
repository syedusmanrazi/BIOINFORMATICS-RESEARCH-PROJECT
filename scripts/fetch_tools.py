"""Retrieve the external alignment and phylogenetics binaries into tools/.

The binaries themselves are not version-controlled; this script is how the repository
stays reproducible. It records the exact URLs and verifies the SHA-256 of each archive
against the digest observed when the project was built, so a silently changed upstream
archive is detected rather than used.

Usage:
    .\\.venv\\Scripts\\python.exe scripts\\fetch_tools.py
"""

from __future__ import annotations

import hashlib
import shutil
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
DOWNLOADS = TOOLS / "_downloads"

# Retrieved 2026-12-31. Digests are of the archives this analysis actually used.
ARCHIVES = [
    {
        "name": "mafft-7.526-win64-signed.zip",
        "url": "https://mafft.cbrc.jp/alignment/software/mafft-7.526-win64-signed.zip",
        "sha256": "7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7",
        "dest": "mafft",
        "verify": "mafft/mafft-win/mafft.bat",
    },
    {
        "name": "iqtree-2.4.0-Windows.zip",
        "url": "https://github.com/iqtree/iqtree2/releases/download/v2.4.0/iqtree-2.4.0-Windows.zip",
        "sha256": "93f488a6cfef96ef664b23fefe5be97c2c80ebcae9cd2031c0cac92b467278be",
        "dest": "iqtree2",
        "verify": "iqtree2/iqtree-2.4.0-Windows/bin/iqtree2.exe",
    },
]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    DOWNLOADS.mkdir(parents=True, exist_ok=True)
    failures: list[str] = []

    for spec in ARCHIVES:
        archive = DOWNLOADS / spec["name"]
        if not archive.exists():
            print(f"Downloading {spec['name']} ...")
            request = urllib.request.Request(
                spec["url"], headers={"User-Agent": "henipavirus-evolutionary-study"}
            )
            with urllib.request.urlopen(request, timeout=600) as response, archive.open("wb") as out:
                shutil.copyfileobj(response, out)

        observed = _sha256(archive)
        if observed != spec["sha256"]:
            failures.append(
                f"{spec['name']}: SHA-256 mismatch.\n"
                f"  expected {spec['sha256']}\n  observed {observed}\n"
                "  The upstream archive has changed. Do not use it without re-verifying "
                "the source and updating this script deliberately."
            )
            continue

        target = TOOLS / spec["dest"]
        with zipfile.ZipFile(archive) as zf:
            zf.extractall(target)

        verified = TOOLS / spec["verify"]
        status = "OK" if verified.exists() else f"MISSING expected executable {verified}"
        print(f"{spec['name']}: sha256 verified, unpacked to {target} -> {status}")
        if not verified.exists():
            failures.append(f"{spec['name']}: {status}")

    if failures:
        print("\nFAILURES:")
        for failure in failures:
            print(" -", failure)
        return 1

    print("\nAll external tools retrieved and verified. "
          "Run scripts/capture_environment.py to record their versions.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
