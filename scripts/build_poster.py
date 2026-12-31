"""Build poster/poster.html and poster/poster.pdf (A1 portrait) from the result tables."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"
OUT = ROOT / "poster"
OUT.mkdir(exist_ok=True)

stats = pd.read_csv(T / "contact_vs_noncontact_stats.csv")
cons = pd.read_csv(T / "per_position_conservation.csv")
res = pd.read_csv(T / "interface_residues_all.csv")
manifest = pd.read_csv(ROOT / "data/metadata/master_manifest.csv")
excl = pd.read_csv(ROOT / "data/metadata/qc_exclusions.csv")
n_seq = int((~manifest.seq_id.isin(excl.seq_id)).sum())
P = stats.iloc[0]
neg = int((stats["difference"] < 0).sum())
sig = stats[(stats.perm_p_one_sided < 0.05) & (~stats.analysis.str.startswith("PRIMARY"))]
n_contact = int(res["contact_4.5A"].sum())
n_copies = res.groupby(["pdb_id", "viral_chain"]).ngroups
n_an = int(cons.analysis_column.sum())

F = "../results/figures/"
html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Poster</title><style>
@page {{ size: 594mm 841mm; margin: 0 }}
* {{ box-sizing: border-box }}
html {{ height:841mm; overflow:hidden }} body {{ margin:0; width:594mm; height:841mm; overflow:hidden; font-family:"Segoe UI",Calibri,Arial,sans-serif; color:#1F2933; background:#FAF8F2;
  font-size:17.5pt; line-height:1.33; display:flex; flex-direction:column; }}
header {{ background:#1F2933; color:#FAF8F2; padding:14mm 22mm 11mm; }}
h1 {{ font-family:Georgia,"Times New Roman",serif; font-size:46pt; line-height:1.08; margin:0 0 7mm; font-weight:700; letter-spacing:-.01em }}
header p {{ margin:0; font-size:17pt; color:#C9D1D9 }}
main {{ padding:9mm 22mm 6mm; display:grid; grid-template-columns:repeat(6,1fr); gap:8mm 10mm; flex:1; align-content:start; min-height:0 }}
section {{ grid-column:span 2; }}
section.w3 {{ grid-column:span 3 }} section.w4 {{ grid-column:span 4 }} section.w6 {{ grid-column:span 6 }}
h2 {{ font-family:Georgia,serif; font-size:25pt; margin:0 0 3mm; border-bottom:3px solid #B3202B; padding-bottom:2mm; display:inline-block }}
p {{ margin:0 0 4mm }} ul {{ margin:0 0 3mm; padding-left:8mm }} li {{ margin-bottom:2.5mm }}
.kpis {{ display:grid; grid-template-columns:1fr 1fr; gap:5mm }}
.kpi b {{ display:block; font-family:Georgia,serif; font-size:36pt; line-height:1; }} .kpi span {{ font-size:13pt; color:#52606D }}
.steps {{ counter-reset:s; list-style:none; padding:0 }}
.steps li {{ counter-increment:s; padding-left:15mm; position:relative; margin-bottom:3.4mm }}
.steps li::before {{ content:counter(s); position:absolute; left:0; top:0; width:10mm; height:10mm; border-radius:50%; background:#1F2933; color:#FAF8F2; text-align:center; font-weight:700; font-size:16pt; line-height:10mm }}
figure {{ margin:0 }} figure img {{ width:100%; display:block; background:#fff; border:1px solid #D9DEE3 }}
figcaption {{ font-size:12.5pt; color:#52606D; margin-top:2mm; line-height:1.3 }}
.result {{ background:#fff; border-left:8px solid #B3202B; padding:5mm 8mm; font-size:20pt }}
.result b.big {{ font-family:Georgia,serif; font-size:34pt; color:#B3202B }}
.small {{ font-size:13pt; line-height:1.3; color:#3E4C59 }}
.limits li {{ font-size:15.5pt }}
footer {{ background:#E9ECEF; padding:5mm 22mm; font-size:12pt; line-height:1.3; color:#3E4C59 }}
</style></head><body>
<header>
<h1>Are the ephrin-binding residues of henipavirus G proteins more conserved than the rest of the protein?</h1>
<p>Comparative sequence and structural bioinformatics of the attachment glycoprotein · {n_seq} sequences, 6 virus groups, 8 ephrin-complex structures · AI-assisted analysis (Claude), audited phase by phase</p>
</header>
<main>
<section><h2>Question</h2>
<p>The henipavirus attachment glycoprotein <b>G</b> docks onto ephrin receptors. Crystal structures show which G residues touch ephrin in Nipah, Hendra, Ghana and Cedar viruses.</p>
<p><b>Do those contact residues vary less across the genus than the other residues of G?</b> If so, the interface may be under constraint; if not, the surface is not unusually conserved in these data.</p>
<p class="small">Conservation is descriptive. It is not evidence of selection, receptor specificity or infectivity.</p></section>

<section><h2>Approach</h2>
<ol class="steps">
<li>{n_seq} G proteins from NCBI, each checked against its genome record; 3 duplicates logged and excluded</li>
<li>MAFFT L-INS-i alignment, 672 columns ({n_an} usable)</li>
<li>IQ-TREE 2 tree, FLU+G4, UFBoot2 + SH-aLRT</li>
<li>Per-column Shannon entropy, species-weighted</li>
<li>8 PDB complexes: G residues within 4.5 Å of ephrin, mapped to alignment columns (checked against SIFTS)</li>
<li>Circular-shift permutation test and block bootstrap</li>
</ol></section>

<section><h2>Data at a glance</h2>
<div class="kpis">
<div class="kpi"><b>{n_seq}</b><span>curated G sequences</span></div>
<div class="kpi"><b>8</b><span>ephrin complexes ({n_copies} copies)</span></div>
<div class="kpi"><b>{n_contact}</b><span>contact residues, all copies</span></div>
<div class="kpi"><b>{int(P.n_contact_columns)}</b><span>contact alignment columns</span></div>
</div>
<p class="small" style="margin-top:5mm">Nipah 5 · Hendra 4 · Cedar 2 · Ghana 1 · Langya 3 · Mojiang 2. Langya and Mojiang have no ephrin complex.</p></section>

<section class="w4"><h2>Result</h2>
<div class="result">Contact columns: <b>{P.mean_contact:.2f}</b> bits of entropy vs <b>{P.mean_comparison:.2f}</b> for all other columns.<br>
Difference <b class="big">{P['difference']:+.2f}</b> bits, 95% CI {P.boot95_low:+.2f} to {P.boot95_high:+.2f}, permutation <i>p</i> = {P.perm_p_one_sided:.2f}
&rarr; <b>not distinguishable from no difference.</b></div>
<figure style="margin-top:6mm;width:90%"><img src="{F}fig05_contact_vs_noncontact.png"><figcaption><b>Figure 5.</b> (A) Entropy of contact columns and comparison sets, bar = mean. (B) Effect sizes with 95% block-bootstrap CI; negative = contact columns less variable.</figcaption></figure></section>

<section><h2>What held up</h2>
<ul>
<li>All <b>{neg} of {len(stats)}</b> estimates are negative: contact columns are, if anything, a little less variable.</li>
<li><b>{len(sig)} of {len(stats)-1}</b> secondary tests reach <i>p</i> &lt; 0.05 (vs exposed non-contact columns, p = 0.015; 5.5 Å cutoff). None is corrected for multiple testing.</li>
<li>Mapping verified: every observed residue matches SIFTS numbering; 8 unit tests pass.</li>
</ul></section>

<section class="w4"><h2>Experimentally observed contacts</h2>
<figure style="width:92%"><img src="{F}fig04_interface_map.png"><figcaption><b>Figure 4.</b> Alignment columns with a G residue within 4.5 Å of ephrin, per structure. Contact columns are largely shared across Nipah, Hendra, Cedar and Ghana G and across ephrin-B1, -B2 and -B3.</figcaption></figure></section>

<section><h2>Conservation along G</h2>
<figure><img src="{F}fig03_conservation_profile.png"><figcaption><b>Figure 3.</b> Entropy per column, rolling mean (black) and contact columns (red ticks).</figcaption></figure></section>

<section><h2>Phylogeny of G</h2>
<figure style="width:84%"><img src="{F}fig01_ml_tree.png"><figcaption><b>Figure 1.</b> ML tree (FLU+G4). Only 7 of 14 internal branches are well supported. Ghana's grouping with Langya/Mojiang is weak (52/64) and probably affected by long branches. Gene tree, midpoint-rooted, no outgroup.</figcaption></figure></section>

<section class="w4"><h2>Limits and conclusion</h2>
<ul class="limits">
<li>Six virus groups, Ghana a single sequence, chosen for divergence: <b>low power</b>.</li>
<li>Columns are autocorrelated and lineages related; permutation and block bootstrap address the first, not the second.</li>
<li>No codon-based analysis: <b>no claim about selection</b>.</li>
<li>Cedar is 3 of 8 structures; contacts are geometric, not energetic.</li>
<li>Novelty is not claimed; literature screened from abstracts in Europe PMC only.</li>
</ul>
<p><b>Conclusion.</b> In this small sample, ephrin-contact residues are not demonstrably more conserved than the rest of G. The consistent direction of all estimates justifies a larger, codon-aware follow-up, not a conclusion.</p></section>
</main>
<footer><b>Key references.</b> Bowden et al. 2008 Nat Struct Mol Biol, doi:10.1038/nsmb.1435 · Xu et al. 2008 PNAS, doi:10.1073/pnas.0804797105 · Lee et al. 2015 PNAS, doi:10.1073/pnas.1501690112 · Laing et al. 2019 PNAS, doi:10.1073/pnas.1911773116 · Pryce et al. 2020 Life Sci Alliance, doi:10.26508/lsa.201900578 · Katoh &amp; Standley 2013 MBE, doi:10.1093/molbev/mst010 · Minh et al. 2020 MBE, doi:10.1093/molbev/msaa015.
Full list in the report. <b>AI disclosure:</b> analysis, code and drafting by Claude (Anthropic); every phase audited in <code>results/audits/</code>. Data: NCBI, RCSB PDB. Code: project repository (not yet published).</footer>
</body></html>"""
(OUT / "poster.html").write_text(html, encoding="utf-8")
edge = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
pdf = OUT / "poster.pdf"
if edge.exists():
    subprocess.run([str(edge), "--headless", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={pdf}",
                    (OUT / "poster.html").as_uri()], check=False, timeout=240, capture_output=True)
    if pdf.exists():
        print("poster.pdf pages:", len(re.findall(rb"/Type\s*/Page[^s]", pdf.read_bytes())))
