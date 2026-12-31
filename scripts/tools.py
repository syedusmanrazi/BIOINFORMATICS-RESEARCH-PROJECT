"""Wrappers for the locally unpacked MAFFT and IQ-TREE 2 binaries (see fetch_tools.py)."""

from __future__ import annotations

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAFFT_BAT = ROOT / "tools" / "mafft" / "mafft-win" / "mafft.bat"
IQTREE = ROOT / "tools" / "iqtree2" / "iqtree-2.4.0-Windows" / "bin" / "iqtree2.exe"


def run_mafft(in_fasta: Path, out_fasta: Path, args: list[str], log_path: Path | None = None) -> str:
    """Run MAFFT on in_fasta, writing the alignment to out_fasta.

    MAFFT's Windows launcher uses the *current directory* as its working directory and its
    bundled Cygwin runtime expects relative paths, so the call is made from the input file's
    directory with the bare file name. Returns MAFFT's stderr (its progress/log text).
    """
    in_fasta = Path(in_fasta).resolve()
    out_fasta = Path(out_fasta).resolve()
    cmd = ["cmd", "/c", str(MAFFT_BAT), *args, in_fasta.name]
    with out_fasta.open("wb") as out:
        proc = subprocess.run(cmd, cwd=in_fasta.parent, stdout=out, stderr=subprocess.PIPE,
                              timeout=3600)
    log = proc.stderr.decode("utf-8", errors="replace")
    if log_path is not None:
        Path(log_path).write_text(log, encoding="utf-8")
    if proc.returncode != 0 or out_fasta.stat().st_size == 0:
        raise RuntimeError(f"MAFFT failed (exit {proc.returncode}):\n{log[-2000:]}")
    return log


def run_iqtree(args: list[str], cwd: Path) -> str:
    proc = subprocess.run([str(IQTREE), *args], cwd=cwd, capture_output=True, text=True,
                          timeout=7200)
    if proc.returncode != 0:
        raise RuntimeError(f"IQ-TREE failed (exit {proc.returncode}):\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}")
    return proc.stdout
