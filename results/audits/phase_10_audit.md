# Phase 10 Audit - Streamlit dashboard

**Date:** 2026-12-31 · **Verdict:** PASS

## Executed
`dashboard/app.py` (Streamlit 1.69.0, Plotly 7.3.0, py3Dmol 3.0.0), `dashboard/README.md`,
`tests/test_dashboard.py`. 7 sections: Overview, Sequences, Conservation explorer, Phylogeny, Structures,
Statistics, Methods & limits.

## Checks
- Streamlit AppTest rendered all 7 pages with no exceptions (test passes).
- I ran the server locally (port 8765, since stopped) and viewed it in the browser pane: Overview and the
  Structures page. The 3D viewer showed the 2VSM Nipah G chain in grey with contact residues as red sticks and
  the ephrin chain in blue. The other pages were exercised only by AppTest, not looked at by eye.
- Defects found and fixed: the caveat box was unreadable in the dark theme (light box, inherited white
  text); the viewer was fixed at 700 px and clipped; deprecated Streamlit calls (`use_container_width`,
  `components.html`) replaced; the 3D payload is trimmed to the two chains of the selected copy.
- Numbers on the Overview page are computed from the results tables. I found and corrected one wording
  error in my own text: the analysis count is 21 including the primary, not 21 secondary.
- The 3D iframe is a `data:` URL, so it has no access to the app; its content is the viewer plus coordinates
  from files this project downloaded from RCSB.

## Limits
- No deployment: it runs locally only (no Streamlit Cloud, no public URL).
- The viewer needs a CDN (3Dmol.js) and the structure files; without them it shows a warning.
- No accessibility audit beyond Streamlit defaults; the Plotly chart is not screen-reader friendly.
