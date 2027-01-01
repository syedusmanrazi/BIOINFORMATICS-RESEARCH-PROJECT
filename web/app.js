/* Static dashboard for the henipavirus G conservation study.
   All values come from the JSON in data/, which scripts/build_static_site.py writes straight from
   the analysis output files. Nothing is computed here except the rolling mean drawn on the
   conservation plot, which is presentation only. */

const SECTIONS = [
  ["overview", "Overview"],
  ["sequences", "Sequences"],
  ["conservation", "Conservation explorer"],
  ["phylogeny", "Phylogeny"],
  ["structures", "Structures"],
  ["statistics", "Statistics"],
  ["methods", "Methods & limits"],
];

const INK = "#1F2933", MUTED = "#6B7785", CONTACT = "#B3202B", ACCENT = "#0072B2";
const FONT = { family: "Inter, -apple-system, Segoe UI, Roboto, sans-serif", size: 12, color: INK };
const PLOT_CFG = { displayModeBar: false, responsive: true };

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const isNum = (v) => v !== "" && v !== null && v !== undefined && !isNaN(Number(v));

let DATA = {};

/* ------------------------------------------------------------------ helpers */
function table(el, columns, rows, opts = {}) {
  const limit = opts.limit || rows.length;
  const shown = rows.slice(0, limit);
  el.innerHTML =
    "<thead><tr>" + columns.map((c) => `<th>${esc(c)}</th>`).join("") + "</tr></thead><tbody>" +
    shown.map((r) => "<tr>" + r.map((v) => {
      const n = isNum(v);
      return `<td class="${n ? "num" : ""}">${v === null || v === undefined ? "" : esc(v)}</td>`;
    }).join("") + "</tr>").join("") +
    "</tbody>";
  if (rows.length > shown.length) {
    el.insertAdjacentHTML("beforeend",
      `<tfoot><tr><td colspan="${columns.length}" style="color:${MUTED}">` +
      `Showing the first ${shown.length} of ${rows.length} rows.</td></tr></tfoot>`);
  }
}

function segment(el, onChange) {
  el.addEventListener("click", (e) => {
    const b = e.target.closest("button");
    if (!b) return;
    [...el.querySelectorAll("button")].forEach((x) => x.setAttribute("aria-pressed", String(x === b)));
    onChange(b.dataset.v);
  });
  return () => el.querySelector('button[aria-pressed="true"]').dataset.v;
}

function md(text) {
  return window.marked ? window.marked.parse(text) : `<pre>${esc(text)}</pre>`;
}

/* ------------------------------------------------------------------ navigation */
function buildNav() {
  $("nav").innerHTML = SECTIONS.map(([id, label], i) =>
    `<button data-s="${id}" aria-current="${i === 0}"><span class="dot"></span>${label}</button>`).join("");
  $("nav").addEventListener("click", (e) => {
    const b = e.target.closest("button");
    if (b) show(b.dataset.s);
  });
  window.addEventListener("hashchange", () => show(location.hash.slice(1) || "overview"));
}

function show(id) {
  if (!SECTIONS.some(([s]) => s === id)) id = "overview";
  SECTIONS.forEach(([s]) => $(s).classList.toggle("hide", s !== id));
  [...$("nav").querySelectorAll("button")].forEach((b) =>
    b.setAttribute("aria-current", String(b.dataset.s === id)));
  if (location.hash.slice(1) !== id) history.replaceState(null, "", "#" + id);
  window.scrollTo({ top: 0 });
  if (id === "sequences") drawIdentity();
  if (id === "conservation") drawConservation();
  if (id === "structures") drawStructure();
}

/* ------------------------------------------------------------------ overview */
function renderOverview() {
  const m = DATA.meta, p = m.primary;
  $("repoLink").href = m.repo;
  $("kpis").innerHTML = [
    [m.n_sequences, "curated G sequences"],
    [m.n_groups, "virus groups"],
    [m.n_analysis_columns, `analysis columns of ${m.n_columns}`],
    [m.n_structures, "ephrin-complex structures"],
    [m.n_contacts, "contact residues (all copies)"],
  ].map(([v, l]) => `<div class="kpi"><b>${v}</b><span>${esc(l)}</span></div>`).join("");

  const verdict = p.p >= 0.05 ? "not statistically distinguishable from no difference" : "nominally significant";
  $("primaryText").innerHTML =
    `The ${p.n_contact_columns} ephrin-contact columns have mean entropy <b>${p.mean_contact.toFixed(2)}</b> bits ` +
    `against <b>${p.mean_comparison.toFixed(2)}</b> bits for the other ${p.n_comparison_columns} analysis columns, ` +
    `a difference of <b>${p.difference > 0 ? "+" : ""}${p.difference.toFixed(2)}</b> bits ` +
    `(95% block-bootstrap CI ${p.ci_low > 0 ? "+" : ""}${p.ci_low.toFixed(2)} to ` +
    `${p.ci_high > 0 ? "+" : ""}${p.ci_high.toFixed(2)}; permutation p = ${p.p.toFixed(2)}). ` +
    `The difference is <b>${verdict}</b> in this sample.`;
  $("primaryNote").textContent =
    `All ${m.n_negative} of ${m.n_analyses} analyses (primary plus secondary) point the same way, with contact ` +
    `columns slightly less variable, but only ${m.n_nominal} reach nominal significance and none is corrected ` +
    `for multiple testing. Six virus groups, one of them a single sequence, chosen to maximise divergence, give ` +
    `low power. Conservation here is descriptive: it is not evidence of selection, receptor specificity or infectivity.`;
}

/* ------------------------------------------------------------------ sequences */
let speciesOn = new Set();

function renderSequences() {
  const s = DATA.sequences, m = DATA.meta;
  const iSpecies = s.columns.indexOf("species");
  const groups = [...new Set(s.rows.map((r) => r[iSpecies]))];
  speciesOn = new Set(groups);
  $("speciesFilter").innerHTML =
    `<div class="control"><label>Virus group</label><div class="seg" id="segSpecies">` +
    groups.map((g) => `<button data-v="${esc(g)}" aria-pressed="true" style="border-bottom:3px solid ${
      m.species_colours[g] || MUTED}">${esc(g)}</button>`).join("") + "</div></div>";
  $("segSpecies").addEventListener("click", (e) => {
    const b = e.target.closest("button");
    if (!b) return;
    const g = b.dataset.v;
    speciesOn.has(g) ? speciesOn.delete(g) : speciesOn.add(g);
    if (!speciesOn.size) speciesOn = new Set(groups);
    [...$("segSpecies").querySelectorAll("button")].forEach((x) =>
      x.setAttribute("aria-pressed", String(speciesOn.has(x.dataset.v))));
    seqRows();
  });
  seqRows();
  table($("exclTable"), s.excluded_columns, s.excluded_rows);
}

function seqRows() {
  const s = DATA.sequences, i = s.columns.indexOf("species");
  table($("seqTable"), s.columns, s.rows.filter((r) => speciesOn.has(r[i])));
}

let identityDrawn = false;
function drawIdentity() {
  if (identityDrawn) return;
  identityDrawn = true;
  const d = DATA.sequences.identity;
  Plotly.newPlot($("identityPlot"), [{
    type: "heatmap", z: d.matrix, x: d.labels, y: d.labels,
    colorscale: [[0, "#F7F4EA"], [1, "#1B4F8A"]], zmin: 0, zmax: 100,
    colorbar: { title: { text: "% id", font: FONT }, tickfont: FONT },
    hovertemplate: "%{y} vs %{x}<br>%{z:.1f}% identity<extra></extra>",
  }], {
    height: 560, margin: { l: 110, r: 10, t: 10, b: 110 }, font: FONT,
    paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    yaxis: { autorange: "reversed" },
  }, PLOT_CFG);
}

/* ------------------------------------------------------------------ conservation */
let getWeight, getMetric;

function renderConservation() {
  const c = DATA.conservation, n = c.column.length;
  $("refSelect").innerHTML = Object.keys(c.refs).map((r) => `<option>${esc(r)}</option>`).join("");
  $("rangeLo").max = n; $("rangeHi").max = n; $("rangeHi").value = n;
  getWeight = segment($("segWeight"), drawConservation);
  getMetric = segment($("segMetric"), drawConservation);
  $("refSelect").addEventListener("change", drawConservation);
  for (const el of [$("rangeLo"), $("rangeHi")]) el.addEventListener("input", drawConservation);
}

function rollingMean(y, win) {
  const half = Math.floor(win / 2), out = new Array(y.length).fill(null);
  for (let i = 0; i < y.length; i++) {
    let s = 0, k = 0;
    for (let j = Math.max(0, i - half); j <= Math.min(y.length - 1, i + half); j++) {
      if (y[j] !== null) { s += y[j]; k++; }
    }
    if (k >= 8) out[i] = s / k;
  }
  return out;
}

function drawConservation() {
  const c = DATA.conservation;
  let lo = +$("rangeLo").value, hi = +$("rangeHi").value;
  if (lo > hi) [lo, hi] = [hi, lo];
  $("rangeLabel").textContent = `${lo}–${hi}`;
  const key = (getMetric() === "entropy" ? "entropy_bits" : "dominant_freq") +
    (getWeight() === "sw" ? "_species_weighted" : "");
  const ref = $("refSelect").value;
  const label = getMetric() === "entropy" ? "Shannon entropy (bits)" : "Dominant-residue frequency";

  const idx = [];
  for (let i = 0; i < c.column.length; i++) if (c.column[i] >= lo && c.column[i] <= hi) idx.push(i);
  const x = idx.map((i) => c.column[i]);
  const y = idx.map((i) => (c.analysis[i] ? c[key][i] : null));
  const roll = rollingMean(y, 15);
  const top = Math.max(...y.filter((v) => v !== null)) * 1.04 || 1;
  const ci = idx.filter((i) => c.contact[i]);

  Plotly.react($("consPlot"), [
    {
      x, y, mode: "lines", name: label, line: { color: ACCENT, width: 1 },
      customdata: idx.map((i) => [c.refs[ref][i] || "—", c.dominant_aa[i], c.gap_frequency[i]]),
      hovertemplate: `column %{x}<br>%{y:.2f}<br>${ref} residue %{customdata[0]}` +
        "<br>dominant %{customdata[1]}, gaps %{customdata[2]:.2f}<extra></extra>",
    },
    { x, y: roll, mode: "lines", name: "15-column rolling mean", line: { color: INK, width: 2.5 }, hoverinfo: "skip" },
    {
      x: ci.map((i) => c.column[i]), y: ci.map(() => top), mode: "markers",
      name: "contact (≥1 structure, 4.5 Å)",
      marker: { symbol: "line-ns", color: CONTACT, size: 10, line: { width: 2, color: CONTACT } },
      customdata: ci.map((i) => [c.n_struct[i], c.refs[ref][i] || "—"]),
      hovertemplate: `column %{x}: contact in %{customdata[0]}/${DATA.meta.n_structures} structures` +
        `<br>${ref} residue %{customdata[1]}<extra></extra>`,
    },
  ], {
    height: 430, margin: { l: 56, r: 10, t: 34, b: 46 }, font: FONT,
    paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    xaxis: { title: { text: "Alignment column" }, gridcolor: "#EFEDE6", zeroline: false },
    yaxis: { title: { text: label }, gridcolor: "#EFEDE6", zeroline: false },
    legend: { orientation: "h", y: 1.16, x: 0 }, hovermode: "closest",
  }, PLOT_CFG);

  table($("consTable"),
    ["column", `${ref} residue`, "dominant", "distinct", "gap freq", label, "contact", "structures"],
    idx.map((i) => [
      c.column[i], c.refs[ref][i] || "—", c.dominant_aa[i], c.n_distinct[i], c.gap_frequency[i].toFixed(2),
      c.analysis[i] ? c[key][i].toFixed(3) : "—", c.contact[i] ? "yes" : "", c.n_struct[i] || "",
    ]), { limit: 400 });
}

/* ------------------------------------------------------------------ structures */
let viewer = null, getCut;

function renderStructures() {
  $("pdbSelect").innerHTML = DATA.structures.map((s) =>
    `<option value="${esc(s.pdb)}">${esc(s.pdb)} — ${esc(s.virus)}</option>`).join("");
  getCut = segment($("segCut"), drawStructure);
  $("pdbSelect").addEventListener("change", () => { fillChains(); drawStructure(); });
  $("chainSelect").addEventListener("change", drawStructure);
  fillChains();
}

function currentStructure() {
  return DATA.structures.find((s) => s.pdb === $("pdbSelect").value) || DATA.structures[0];
}

function fillChains() {
  $("chainSelect").innerHTML = currentStructure().copies.map((c) =>
    `<option value="${esc(c.chain)}">${esc(c.chain)}</option>`).join("");
}

async function drawStructure() {
  const s = currentStructure();
  const copy = s.copies.find((c) => c.chain === $("chainSelect").value) || s.copies[0];
  const cut = getCut ? getCut() : "c45";
  const contacts = copy.residues.filter((r) => r[cut]);

  $("pdbCaption").textContent =
    `${s.pdb}: ${s.virus} G with ${s.receptor}; viral chains ${s.viral_chains}, receptor chains ` +
    `${s.receptor_chains}. Construct mapped to ${s.reference} positions ${s.range} ` +
    `(identity ${Math.round(s.identity * 100)}%). Author numbering agrees with the SIFTS mapping for ` +
    `${Math.round(s.sifts_agreement * 100)}% of observed residues.`;
  $("contactCount").textContent = contacts.length;
  table($("resTable"), ["PDB res", "aa", "ref pos", "aln col", "min dist Å", "rel SASA"],
    contacts.map((r) => [r.id, r.aa, r.ref ?? "", r.col ?? "", r.d.toFixed(3), r.rsa ?? ""]));

  if (!copy.cif || !window.$3Dmol) {
    $("viewer").innerHTML = '<p class="caption" style="padding:16px">3D viewer unavailable for this copy.</p>';
    return;
  }
  const text = await fetch(copy.cif).then((r) => r.text());
  if (!viewer) viewer = $3Dmol.createViewer($("viewer"), { backgroundColor: "white" });
  viewer.clear();
  viewer.addModel(text, "cif");
  viewer.setStyle({}, {});
  viewer.setStyle({ chain: copy.chain }, { cartoon: { color: "#C9D1D9" } });
  viewer.setStyle({ chain: copy.partner }, { cartoon: { color: "#56B4E9", opacity: 0.55 } });
  viewer.addStyle(
    { chain: copy.chain, resi: contacts.map((r) => parseInt(r.id, 10)) },
    { stick: { color: CONTACT } });
  viewer.zoomTo({ chain: [copy.chain, copy.partner] });
  viewer.render();
}

/* ------------------------------------------------------------------ statistics & methods */
function renderStatistics() {
  const s = DATA.stats;
  table($("statsTable"), s.columns, s.rows);
}

function renderMethods() {
  const m = DATA.methods;
  $("phyloText").innerHTML = md(m.phylogeny);
  $("summaries").innerHTML = md(m.alignment) + md(m.conservation);
  $("audits").innerHTML = Object.entries(m.audits).map(([name, body]) =>
    `<details><summary>${esc(name)}</summary><div class="md">${md(body)}</div></details>`).join("");
  $("versions").textContent = m.versions;
}

/* ------------------------------------------------------------------ boot */
(async function main() {
  const names = ["meta", "conservation", "sequences", "structures", "stats", "methods"];
  const loaded = await Promise.all(names.map((n) => fetch(`data/${n}.json`).then((r) => r.json())));
  names.forEach((n, i) => (DATA[n] = loaded[i]));
  buildNav();
  renderOverview();
  renderSequences();
  renderConservation();
  renderStructures();
  renderStatistics();
  renderMethods();
  show(location.hash.slice(1) || "overview");
})();
