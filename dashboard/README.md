# Dashboard

> The published dashboard is the static build in [`../web/`](../web/), live at
> <https://henipavirus-g-conservation.vercel.app>. This Streamlit app is the local one: it reads the
> same files in `results/`, needs no build step, and is what the analysis was explored in.

Interactive view of the results. All content is read from `results/` and `data/`; nothing is hard-coded.

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe scripts\download_structures.py      # only needed for the 3D viewer
.\.venv\Scripts\python.exe -m streamlit run dashboard\app.py
```

Sections: Overview, Sequences, Conservation explorer (weighting, metric, residue numbering of a chosen
reference, contact overlay), Phylogeny, Structures (3D viewer + residue table, cutoff selector), Statistics,
Methods & limits (phase audits, environment).

The 3D viewer loads 3Dmol.js from a CDN and needs internet access; the rest works offline.
Smoke test: `python -m unittest tests.test_dashboard`.
