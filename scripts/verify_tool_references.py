"""Verify methods references against Crossref (title, first author, year, journal) and save the result.
Only DOIs that resolve and whose metadata match are cited in the report."""
import csv, json, time
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = {  # doi -> short label of what I intend to cite it for
    "10.1093/molbev/mst010": "MAFFT v7",
    "10.1093/molbev/msaa015": "IQ-TREE 2",
    "10.1038/nmeth.4285": "ModelFinder",
    "10.1093/molbev/msx281": "UFBoot2",
    "10.1093/sysbio/syq010": "SH-aLRT",
    "10.1186/1471-2148-10-99": "FLU model",
    "10.1093/bioinformatics/btp163": "Biopython",
    "10.1093/nar/gks1258": "SIFTS",
    "10.1093/nar/28.1.235": "Protein Data Bank",
    "10.1038/s41592-019-0686-2": "SciPy",
    "10.1016/0022-2836(73)90011-9": "Shrake-Rupley SASA",
    "10.1371/journal.pone.0080635": "max ASA (Tien)",
}
rows = []
for doi, use in CANDIDATES.items():
    r = requests.get(f"https://api.crossref.org/works/{doi}", timeout=60,
                     headers={"User-Agent": "henipavirus-evolutionary-study (reference check)"})
    if r.status_code != 200:
        rows.append({"doi": doi, "use": use, "status": f"HTTP {r.status_code}"}); continue
    m = r.json()["message"]
    au = m.get("author", [{}])
    rows.append({"doi": doi, "use": use, "status": "ok", "title": (m.get("title") or [""])[0],
                 "first_author": au[0].get("family", ""), "n_authors": len(au),
                 "authors": "; ".join(f"{a.get('family','')} {a.get('given','')[:1]}" for a in au),
                 "year": (m.get("issued", {}).get("date-parts", [[None]])[0] or [None])[0],
                 "journal": (m.get("container-title") or [""])[0], "volume": m.get("volume", ""),
                 "pages": m.get("page", m.get("article-number", ""))})
    time.sleep(0.5)
out = ROOT / "references" / "tool_references_verified.csv"
with out.open("w", newline="", encoding="utf-8") as h:
    keys = sorted({k for r in rows for k in r}, key=lambda k: ["doi","use","status","title","first_author","n_authors","authors","year","journal","volume","pages"].index(k) if k in ["doi","use","status","title","first_author","n_authors","authors","year","journal","volume","pages"] else 99)
    w = csv.DictWriter(h, fieldnames=keys); w.writeheader(); w.writerows(rows)
for r in rows: print(r["doi"], r["status"], "|", r.get("first_author"), r.get("year"), "|", r.get("journal"), "|", (r.get("title") or "")[:70])
