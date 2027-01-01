"""Replace the local Windows user name and absolute project paths in text files with placeholders.

Run before publishing (and after re-running tools whose logs record absolute paths):
    python scripts/scrub_local_paths.py            # dry run: list files that contain the user name
    python scripts/scrub_local_paths.py --apply    # rewrite them
The user name is taken from the current account (Path.home().name), so it is not stored in this file.
Skips .venv, tools, structures and .git. Files it cannot sanitise (non-UTF-8, gzip) are reported.
"""
import re, sys, gzip
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
USER = re.escape(Path.home().name)
apply = "--apply" in sys.argv
SKIP = {".venv", "tools", "structures", ".git", "__pycache__"}
repo = re.compile(r"[A-Za-z]:[\\/]+Users[\\/]+" + USER + r"[\\/]+Desktop[\\/]+claude skills[\\/]+" + re.escape(ROOT.name), re.I)
home = re.compile(r"[A-Za-z]:[\\/]+Users[\\/]+" + USER, re.I)
# The Windows account name is a prefix of the owner's public GitHub handle (syedusmanrazi), which
# belongs in the repository. Only flag the bare name, not a longer identifier that contains it.
loose = re.compile(r"(?<![A-Za-z0-9])" + USER + r"(?![A-Za-z0-9])", re.I)
hits, binary_hits = {}, []
for f in ROOT.rglob("*"):
    if not f.is_file() or any(part in SKIP for part in f.relative_to(ROOT).parts) or f.name == Path(__file__).name:
        continue
    raw = f.read_bytes()
    gz = f.suffix == ".gz"
    data = gzip.decompress(raw) if gz else raw
    if not loose.search(data.decode("latin-1")):
        continue
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        binary_hits.append(str(f.relative_to(ROOT))); continue
    if gz:
        binary_hits.append(str(f.relative_to(ROOT)) + " (gz)"); continue
    new = repo.sub("<repo>", text); new = home.sub("<home>", new); new = loose.sub("user", new)
    hits[str(f.relative_to(ROOT))] = len(loose.findall(text))
    if apply:
        f.write_bytes(new.encode("utf-8"))
for k, v in sorted(hits.items()): print(v, k)
print("files with the user name:", len(hits), "| not sanitisable:", binary_hits)
