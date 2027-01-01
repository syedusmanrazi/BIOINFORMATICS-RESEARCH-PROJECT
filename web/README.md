# Static dashboard (`web/`)

The Streamlit app in `dashboard/` needs a long-running Python process with an open WebSocket.
Vercel's Python runtime serves ASGI/WSGI functions, not persistent servers, so Streamlit cannot run
there. This folder is a static rebuild of the same seven sections that can be hosted on any CDN.

Live: <https://henipavirus-g-conservation.vercel.app>

## What is tracked here

| Tracked | Generated (git-ignored) |
|---|---|
| `index.html`, `app.js`, `styles.css`, `vercel.json` | `data/`, `figures/`, `assets/`, `struct/` |
| `vendor/` (Plotly, 3Dmol.js, marked, with licences) | |

Everything in the generated folders is written straight from `results/` and `data/` by
`scripts/build_static_site.py`; no value is recomputed or hard-coded, so the site cannot drift from
the analysis. The numbers were checked against the source tables (for example 2VSM chain A: 33
contact residues at 4.5 Å, 38 at 5.5 Å, in both the Streamlit app and here).

## Build and deploy

```powershell
.\.venv\Scripts\python.exe scripts\build_static_site.py
vercel deploy web --prod --archive=tgz
```

The libraries in `vendor/` are copied unmodified from npm rather than loaded from a CDN, so the page
has no third-party runtime dependency and works offline. `vendor/VERSIONS.txt` lists versions,
licences and how to refresh them.
