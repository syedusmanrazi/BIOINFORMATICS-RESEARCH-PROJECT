# Phase 9 Audit - Figures

**Date:** 2026-12-31 · **Verdict:** PASS

## Executed / inventory
Seven figure files in six numbered figures (Fig 1, 2a, 2b, 3, 4, 5, 6; 300 dpi PNG + vector PDF) in
`results/figures/`, each produced by a re-runnable script from `results/` data. Requirement of >= 6
publication-quality figures is met (7 panels). Captions: `results/figures/FIGURE_CAPTIONS.md`.

## Checks
- I viewed Figs 1, 3, 4, 5, 6 as rendered PNGs. Fixed: Fig 1 legend/title overlap; Fig 3 was an unreadable
  raw line, so added a 15-column rolling mean and the contact-column ticks, and moved the legend outside the data.
- Fig 2a/2b were viewed in Phase 4. Not re-viewed here.
- Colours are the colour-blind-safe Okabe-Ito set; every colour is also labelled by text.
- Each caption states evidence type (experimental observation vs homology), the weighting, and the non-
  significance of the primary test.

## Gaps
- No 3D structure rendering yet: py3Dmol (HTML) will be added to the dashboard in Phase 10, because it is
  interactive and cannot be exported to a static PNG without a browser step.
- Fig 6 compares to a single reference (Nipah_01) and so is a descriptive view, not a test.
