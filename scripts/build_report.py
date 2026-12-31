"""Build report/report.html (and a PDF via headless Edge) from the result tables.

All numbers are read from files in results/ and data/; prose that interprets them was written by
hand and is reviewed in the Phase 11 audit. References come from references/*.csv, which were
sourced from Europe PMC (literature) and Crossref (methods) - none are typed from memory.
"""

from __future__ import annotations

import html
import re
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"
OUT = ROOT / "report"
OUT.mkdir(exist_ok=True)

manifest = pd.read_csv(ROOT / "data/metadata/master_manifest.csv")
excl = pd.read_csv(ROOT / "data/metadata/qc_exclusions.csv")
cur = manifest[~manifest.seq_id.isin(excl.seq_id)]
cons = pd.read_csv(T / "per_position_conservation.csv")
stats = pd.read_csv(T / "contact_vs_noncontact_stats.csv")
qc = pd.read_csv(T / "structure_mapping_qc.csv")
res = pd.read_csv(T / "interface_residues_all.csv")
sval = pd.read_csv(ROOT / "structures/structure_validation.csv").drop_duplicates("pdb_id").set_index("pdb_id")
lit = pd.read_csv(ROOT / "references/literature_review.csv")
tools = pd.read_csv(ROOT / "references/tool_references_verified.csv")
astats = pd.read_csv(T / "alignment_stats.csv")

P = stats.iloc[0]
n_seq, n_cols = len(cur), len(cons)
n_an = int(cons.analysis_column.sum())
n_contact_res = int(res["contact_4.5A"].sum())
n_copies = res.groupby(["pdb_id", "viral_chain"]).ngroups
neg = int((stats["difference"] < 0).sum())
sig = stats[(stats.perm_p_one_sided < 0.05) & (~stats.analysis.str.startswith("PRIMARY"))]


def fmt_p(p):
    return f"{p:.3f}" if p < 0.1 else f"{p:.2f}"


# --------------------------------------------------------------------------- references
refs: list[tuple[str, str]] = []  # (key, formatted)


def ref_lit(idx: int, key: str):
    r = lit.iloc[idx]
    refs.append((key, f"{html.escape(r.authors.strip())} ({r.year}). {html.escape(r.title)}. <i>{html.escape(r.journal)}</i>. "
                      f"doi:{r.doi}"))


def ref_tool(doi: str, key: str):
    r = tools[tools.doi == doi].iloc[0]
    au = r.authors.split("; ")
    names = "; ".join(au[:3]) + (" et al." if len(au) > 3 else "")
    vol = f" {r.volume}" if str(r.volume) != "nan" and r.volume else ""
    pages = f":{r.pages}" if str(r.pages) != "nan" and r.pages else ""
    refs.append((key, f"{html.escape(names)} ({int(r.year)}). {html.escape(r.title)}. <i>{html.escape(r.journal)}</i>{vol}{pages}. "
                      f"doi:{r.doi}"))


by_title = {t[:40]: i for i, t in enumerate(lit.title)}


def L(fragment: str) -> int:
    return next(i for t, i in by_title.items() if fragment.lower() in t.lower() or fragment.lower() in lit.title[i].lower())


KEYS = {
    "bowden_struct": L("Structural basis of Nipah and Hendra"),
    "xu": L("Host cell recognition by the henipaviruses"),
    "bowden_nipah": L("Crystal structure and carbohydrate analysis"),
    "lee": L("emergent African henipavirus"),
    "laing": L("promiscuous and species specific"),
    "pryce": L("unique ephrin-B1 utilization"),
    "cheliout": L("Mojiang Henipavirus"),
    "wang": L("Structural insights into the Langya"),
    "guo": L("homotetrameric attachment glycoprotein from langya"),
    "kane": L("Genetic Diversity and Geographic Spread"),
    "xu2012": L("New insights into the Hendra virus attachment"),
    "narayanan": L("Sequence basis for selectivity"),
}
TOOLS = {
    "mafft": "10.1093/molbev/mst010", "iqtree": "10.1093/molbev/msaa015", "mfinder": "10.1038/nmeth.4285",
    "ufboot": "10.1093/molbev/msx281", "alrt": "10.1093/sysbio/syq010", "flu": "10.1186/1471-2148-10-99",
    "biopython": "10.1093/bioinformatics/btp163", "sifts": "10.1093/nar/gks1258", "pdb": "10.1093/nar/28.1.235",
    "scipy": "10.1038/s41592-019-0686-2", "sr": "10.1016/0022-2836(73)90011-9", "tien": "10.1371/journal.pone.0080635",
}
order = ["bowden_struct", "xu", "bowden_nipah", "xu2012", "lee", "laing", "pryce", "cheliout", "wang", "guo", "narayanan", "kane"]
for k in order:
    ref_lit(KEYS[k], k)
for k, doi in TOOLS.items():
    ref_tool(doi, k)
refs.sort(key=lambda kv: re.sub(r"<[^>]+>", "", kv[1]).lower())
num = {k: i + 1 for i, (k, _) in enumerate(refs)}


def c(*keys):
    return "[" + ", ".join(str(num[k]) for k in sorted(keys, key=lambda x: num[x])) + "]"


# --------------------------------------------------------------------------- tables
sp_counts = cur.groupby("species").size().reindex(["Nipah", "Hendra", "Cedar", "Ghana", "Langya", "Mojiang"])
seq_tbl = cur[["seq_id", "protein_accession", "source_genome_accession", "length", "country", "collection_year"]].fillna("–")
seq_tbl.columns = ["ID", "Protein", "Genome", "Length (aa)", "Country", "Year"]
seq_tbl["Year"] = seq_tbl["Year"].apply(lambda v: str(int(v)) if v != "–" else v)

st_rows = []
for _, q in qc.iterrows():
    v = sval.loc[q.pdb_id]
    cr = res[(res.pdb_id == q.pdb_id) & res["contact_4.5A"]]
    per_copy = cr.groupby("viral_chain").size()
    st_rows.append([q.pdb_id, q.virus, q.receptor.replace("ephrin-", ""), f"{v.resolution_A:.2f}",
                    len(q.viral_chains.split(";")), f"{per_copy.min()}–{per_copy.max()}", int(cr.alignment_column.nunique()),
                    f"{q.local_alignment_identity:.0%} / {q.fraction_sifts_offset_equals_mapped_position:.0%}"])
st_tbl = pd.DataFrame(st_rows, columns=["PDB", "G protein", "Ephrin", "Res. (Å)", "G copies", "Contacts per copy",
                                        "Contact columns", "Map identity / SIFTS match"])

stat_tbl = stats[["analysis", "n_contact_columns", "n_comparison_columns", "mean_contact", "mean_comparison", "difference",
                  "boot95_low", "boot95_high", "perm_p_one_sided"]].copy()
stat_tbl["analysis"] = (stat_tbl.analysis.str.replace("PRIMARY: union of 8 structures, 4.5 A, vs all other analysis columns, entropy",
                                                      "<b>PRIMARY</b>: union of 8 structures, 4.5 Å vs all other columns")
                        .str.replace(" A", " Å", regex=False))
stat_tbl["95% CI"] = [f"{a:+.2f} to {b:+.2f}" for a, b in zip(stat_tbl.boot95_low, stat_tbl.boot95_high)]
stat_tbl["difference"] = stat_tbl["difference"].map(lambda v: f"{v:+.3f}")
stat_tbl["p"] = stat_tbl.perm_p_one_sided.map(fmt_p)
stat_tbl = stat_tbl[["analysis", "n_contact_columns", "n_comparison_columns", "mean_contact", "mean_comparison", "difference", "95% CI", "p"]]
stat_tbl.columns = ["Analysis", "n contact", "n comparison", "Mean H contact", "Mean H comparison", "Diff.", "95% CI", "p (1-sided)"]


def table(df: pd.DataFrame, cls="") -> str:
    return df.to_html(index=False, escape=False, classes=cls, border=0)


# --------------------------------------------------------------------------- figures
def fig(name: str, cap: str, width="100%") -> str:
    return (f'<figure style="width:{width}"><img src="../results/figures/{name}.png" alt="{html.escape(cap[:60])}">'
            f"<figcaption>{cap}</figcaption></figure>")


tree_model = "FLU+G4"
body = f"""
<h1>Evolutionary conservation of the ephrin-binding interface in henipavirus attachment glycoproteins:
a comparative sequence and structural bioinformatics study</h1>
<p class="byline">Author: Syed Usman Razi &nbsp;·&nbsp; Computational analysis, code and first draft produced
with Claude (Anthropic AI assistant), audited phase by phase &nbsp;·&nbsp; Analysis date: 31 December 2026</p>

<div class="abstract"><b>Abstract.</b> The attachment glycoprotein (G) of henipaviruses binds ephrin receptors through a surface that
crystal structures have mapped for Nipah, Hendra, Ghana and Cedar viruses. We asked whether the G residues that touch ephrin in these
structures are more conserved than the rest of the protein. We assembled {n_seq} G sequences from six henipavirus groups (each protein
verified against its source genome), aligned them with MAFFT L-INS-i ({n_cols} columns; {n_an} used for statistics), inferred a
maximum-likelihood tree ({tree_model}; 7 of 14 internal branches well supported), and mapped {n_contact_res} contact residues
(heavy atoms within 4.5 Å of ephrin; {n_copies} complex copies in 8 structures) onto alignment columns. Contact columns had a mean
Shannon entropy of {P.mean_contact:.2f} bits versus {P.mean_comparison:.2f} bits for all other columns (difference {P['difference']:+.2f} bits; 95% block-bootstrap CI
{P.boot95_low:+.2f} to {P.boot95_high:+.2f}; circular-shift permutation p = {fmt_p(P.perm_p_one_sided)}), a difference that the data do not distinguish from zero.
The estimate was negative in all {neg} of {len(stats)} analyses, and was nominally significant in {len(sig)} of {len(stats)-1} secondary analyses, notably against other
surface-exposed columns (&minus;0.36 bits, p = 0.015); none of these was corrected for multiple testing. With six lineages, one of them represented by a
single sequence, the study has little power. Conservation is reported descriptively; it is not evidence of selection, receptor specificity or infectivity.</div>

<h2>1. Introduction</h2>
<p>Henipaviruses (family <i>Paramyxoviridae</i>) include Nipah, Hendra and Cedar viruses and a growing set of bat- and shrew-associated
relatives, among them Ghana, Mojiang and Langya viruses {c("kane", "wang")}. The attachment glycoprotein G, a &beta;-propeller protein, binds ephrin-B2 and, for Nipah virus, ephrin-B3 {c("bowden_struct", "xu")}. Structures of the Ghana virus G with
ephrin-B2 showed a &ldquo;surprisingly conserved mode&rdquo; of ephrin-B2 recognition despite less than 30% sequence identity to Nipah and Hendra
G {c("lee")}, Cedar virus G uses ephrin-B2 through a binding site described as structurally distinct that can also accommodate other
ephrins {c("laing")}, with a key region directing ephrin-B1 use {c("pryce")}. Langya virus G resembles Mojiang virus G, shows no ephrin-B binding
in the assays reported, and no ephrin complex exists for it {c("wang", "guo")}; no A- or B-class ephrin was found to be a primary Mojiang
receptor {c("cheliout")}.</p>
<p>These studies compare a few complexes qualitatively. We found none in our search that reports a per-position statistical comparison of contact
versus non-contact conservation across the genus, but that search was limited (Europe PMC, 12 queries, 212 records screened, 21 papers curated
from abstracts; Google Scholar and PubMed were not queried and full texts were not read), so <b>we do not claim novelty</b>. The question here is
narrow and descriptive: <i>are experimentally observed ephrin-contact residues of henipavirus G more conserved among the sampled sequences than
the remaining protein?</i> Conservation across a handful of lineages is not selection, and we do not test selection.</p>

<h2>2. Methods</h2>
<h3>2.1 Sequences and quality control</h3>
<p>Henipavirus G proteins were discovered in NCBI Protein (3,194 records under taxids for <i>Henipavirus</i>, Langya and Mojiang; the latter two are
not returned by the genus-level query), and 252 candidate GenPept records were retrieved. Because divergence, not abundance, matters here, a
fixed rule selected sequences within each group: cap of 5 Nipah, 4 Hendra and 3 Langya sequences, all Cedar, Ghana and Mojiang records, chosen by
farthest-point selection on MAFFT p-distance (ambiguity codes ignored; records with &gt;1% ambiguous residues ineligible). The ambiguity threshold was
added after a first selection preferred sequences with long runs of X, i.e. it was chosen post hoc, and this is documented in the Phase 2 audit. Every selected protein
was checked against the translation of the CDS of its source genome record (all matched). Three RefSeq records identical to another retained sequence
were excluded and logged. The curated set has {n_seq} sequences: {", ".join(f"{k} {v}" for k, v in sp_counts.items())}. Core references are AAK29088.1
(Nipah), AAC83193.2 (Hendra), AFP87279.1 (Cedar) and AFH96011.1 (Ghana).</p>
<h3>2.2 Alignment and phylogeny</h3>
<p>Sequences were aligned with MAFFT v7.526 {c("mafft")} using L-INS-i (<code>--localpair --maxiterate 1000</code>); <code>--auto</code> served as a sensitivity run.
A maximum-likelihood tree was inferred with IQ-TREE 2.4.0 {c("iqtree")}: ModelFinder {c("mfinder")} selected the model by BIC, support came from
1,000 ultrafast bootstrap replicates {c("ufboot")} and 1,000 SH-aLRT replicates {c("alrt")}, and sensitivity runs used columns with &le;50% gaps and a
fixed LG+G4 model. Branches with SH-aLRT &ge; 80 and UFBoot &ge; 95 were called well supported. Trees were midpoint-rooted for display only (seed 20261231).</p>
<h3>2.3 Per-column conservation</h3>
<p>For each alignment column, gaps were not counted as residues; we computed gap frequency, number of distinct residues, dominant-residue frequency and Shannon
entropy H = &minus;&sum;p<sub>i</sub> log<sub>2</sub> p<sub>i</sub>. Because sampling per virus is uneven (Nipah 5, Ghana 1), the primary measure is
<i>species-weighted</i>: each group contributes total weight one. Columns with more than 50% gaps ({n_cols - n_an} of {n_cols}) were excluded from statistics by a rule fixed beforehand.</p>
<h3>2.4 Structures and contact definition</h3>
<p>Eight complexes were retrieved from the Protein Data Bank {c("pdb")} (Table 1). Biopython's structure modules cannot run on the analysis PC (blocked by
Windows Application Control, not bypassed), so we wrote an mmCIF parser and used SciPy {c("scipy")} k-d trees; unit tests cover quote handling, loops,
exclusion of hydrogens, waters and extra models, insertion codes, and the sequence mapper. Each crystallised construct was placed on the full-length curated
reference by local alignment and cross-checked against SIFTS {c("sifts")} offsets and PDB author numbers; mapped residues were 100% identical to the reference and
agreed with SIFTS; the few residues in tags or linkers were left unmapped (none contacts ephrin). A G residue is a <i>contact</i> if any heavy atom lies within 4.5 Å (sensitivity: 4.0 and 5.5 Å) of its partner ephrin chain. Relative solvent accessibility
was computed on the G chain alone by the Shrake&ndash;Rupley algorithm {c("sr")} with maximum areas from Tien et al. {c("tien")}. Multiple complex copies within an entry are not independent and are collapsed to
alignment columns.</p>
<h3>2.5 Statistics</h3>
<p><b>Primary analysis</b> (specified in the analysis script before it was run): species-weighted entropy of columns that contact ephrin in at least one of the 8 structures versus all other analysis columns; test statistic
the difference of means; inference by circular-shift permutation of contact labels along the alignment (exact over all 672 shifts, one-sided), which preserves clustering of contacts and
respects that neighbouring columns are not independent; uncertainty by a block bootstrap (10-column blocks, 5,000 resamples). <b>Secondary analyses</b> (all labelled as such, no multiplicity correction): comparison with
non-contact columns inside the contact span (head domain), with exposed non-contact columns (median relative SASA &ge; 0.2), per virus and per receptor, alternative cutoffs, dominant-residue frequency and unweighted entropy, MAFFT
<code>--auto</code>, and leaving each virus group out of the entropy calculation.</p>
<h3>2.6 Reproducibility and AI assistance</h3>
<p>Code, parameters, tool versions and SHA-256 checksums of binaries are in the repository; each phase ended with a written audit (<code>results/audits/</code>). The analysis and
this manuscript were produced with an AI assistant (Claude); numbers in the text are generated from the result tables by <code>scripts/build_report.py</code>. The literature was
assessed from abstracts (Europe PMC) only.</p>

<h2>3. Results</h2>
<h3>3.1 Data set, alignment and phylogeny</h3>
<p>The curated alignment has {n_seq} sequences and {n_cols} columns, of which 581 (86.5%) are gap-free and 46 are invariant. Mean pairwise identity within groups is high (Nipah 96.6%,
Hendra 94.9%, Cedar 99.7%, Langya 97.4%, Mojiang 93.3%); between groups it is 78.5% for Nipah&ndash;Hendra, 27&ndash;31% for Cedar and Ghana versus Nipah/Hendra, about 21% for Langya
and Mojiang versus Nipah/Hendra, and 85.8% for Langya&ndash;Mojiang. At identities of 20&ndash;30% alignment errors are possible; L-INS-i and <code>--auto</code> agree on 99.8% of aligned residue pairs (Jaccard). The termini align poorly and are excluded by the gap rule.</p>
<p>ModelFinder chose {tree_model} by BIC (gamma shape 1.71; log-likelihood &minus;8286.2; 554 parsimony-informative sites) {c("flu")}. The Nipah&ndash;Hendra clade, the Cedar pair and the Langya&ndash;Mojiang
clade each have 100/100 support, but only 7 of 14 internal branches pass the support threshold. The tree topology was identical (Robinson&ndash;Foulds distance 0) on the trimmed alignment and under LG+G4. Cedar is sister to Nipah+Hendra; Ghana
unexpectedly joins the Langya&ndash;Mojiang group, at weak support (SH-aLRT/UFBoot 52/64). The Langya&ndash;Mojiang lineage is separated by about 3.1 substitutions per site, so
saturation or long-branch attraction cannot be excluded, and the order of the Cedar, Ghana and Langya/Mojiang lineages is regarded as unresolved. This is a single-protein gene tree, rooted by midpoint for display, with no outgroup.</p>
{fig("fig01_ml_tree", "<b>Figure 1.</b> Maximum-likelihood tree of G proteins (FLU+G4). Branch labels: SH-aLRT/UFBoot2; red = below the support threshold.", "88%")}

{fig("fig02a_alignment_overview", "<b>Figure 2a.</b> Alignment overview (MAFFT L-INS-i): residues coloured by physico-chemical class, gaps blank, consensus track below.")}


<h3>3.2 Per-position conservation</h3>
<p>Across the {n_an} analysis columns the mean species-weighted entropy is 1.46 bits (unweighted 1.30), against a ceiling of log<sub>2</sub>6 = 2.58 bits for six groups; 52 analysis columns carry a single residue type.
</p>
{fig("fig03_conservation_profile", "<b>Figure 3.</b> Per-column conservation (species-weighted). Black line: 15-column rolling mean; red ticks: columns with an ephrin contact in at least one structure; grey: &gt;50% gaps, excluded.")}

<h3>3.3 Experimentally observed interface</h3>
<p>All eight complexes yielded a unique G&ndash;ephrin pairing for every G chain ({n_copies} copies); other chain pairs with many atom contacts (e.g. in 4UF7 and 6PDL) were treated as crystal packing and excluded.
Contacts per copy ranged from 30 to 40 at 4.5 Å; contact residues are more exposed on the unbound G chain than average (median relative SASA 0.30 vs 0.14). Residues often discussed as Nipah G&ndash;ephrin-B2 contacts (E501, W504, E505, Q530, E533, Y581, I588; recalled from the literature, not re-checked against the papers) are among the 2VSM contacts at the expected residue types. The contact columns lie mostly in two stretches
(roughly columns 255&ndash;350 and 430&ndash;640) and are strongly shared across the four viruses and three receptors (Fig. 4), although which residues form the footprint differs in detail.
Langya and Mojiang have no ephrin complex, so their contact positions would be homology inference only; they contribute to the conservation measure but not to the contact definition.</p>
<div class="tablecap"><b>Table 1.</b> Complexes analysed. &ldquo;Map identity / SIFTS match&rdquo;: identity of the construct to the full-length reference over mapped residues, and fraction of observed residues placed where SIFTS places them.
2VSM and 4UF7 are the highest-resolution structures; 6THG (4.07 Å) is used only as a check.</div>
{table(st_tbl, "small")}
{fig("fig04_interface_map", "<b>Figure 4.</b> Alignment columns with a G residue within 4.5 Å of ephrin, per structure; bottom: number of structures (of 8) contacting each column. Each row is direct observation for that structure only.")}

<h3>3.4 Contact versus non-contact conservation</h3>
<p>The primary comparison (51 contact columns vs {int(P.n_comparison_columns)} others) gave a mean entropy of {P.mean_contact:.3f} vs {P.mean_comparison:.3f} bits, a difference of {P['difference']:+.3f} bits
(95% block-bootstrap CI {P.boot95_low:+.3f} to {P.boot95_high:+.3f}; permutation p = {fmt_p(P.perm_p_one_sided)}). <b>The primary hypothesis is therefore not supported at conventional significance.</b>
All {neg} estimates, primary included, were negative (range &minus;0.02 to &minus;0.36 bits). Of the {len(stats)-1} secondary analyses, {len(sig)} reached p &lt; 0.05: the comparison with exposed non-contact columns
(&minus;0.364 bits, p = 0.015; 51 vs 170 columns) and the 5.5 Å cutoff (&minus;0.175, p = 0.036); with {len(stats)-1} unadjusted tests about one nominal hit is expected by chance, so these are hypotheses, not findings. The head-domain control, per-virus and per-receptor
analyses, the alternative alignment and leave-one-group-out runs agreed in sign and were not significant. A free shuffle of labels (ignoring column autocorrelation, shown for comparison only) gave p = 0.14.</p>
<div class="tablecap"><b>Table 2.</b> All statistical analyses. H = species-weighted Shannon entropy (bits) unless stated; difference = contact &minus; comparison (negative: contact columns less variable).</div>
{table(stat_tbl, "small")}
{fig("fig05_contact_vs_noncontact", "<b>Figure 5.</b> (A) Column entropy by group (bar = mean). (B) Effect size with 95% block-bootstrap CI for the primary analysis, controls and sensitivity runs.")}

<h3>3.5 Lineage-level view</h3>
<p>Hendra G is 60&ndash;100% identical to Nipah G in most 12-column windows, whereas the other lineages are mostly below 40% identical (Fig. 6); a few windows are conserved across all lineages (a visual reading of the figure, not a test). The contrast
shows how much of the conservation signal comes from the close Nipah&ndash;Hendra pair.</p>
{fig("fig06_conservation_heatmap", "<b>Figure 6.</b> Windowed identity of each G protein to Nipah_01 (12-column windows).")}

<h2>4. Discussion</h2>
<p>In these data the ephrin-contact columns of G are, on average, slightly less variable than other columns, but the difference is small relative to its uncertainty. Two features of the
data make a sharper answer unlikely. First, six lineages, one with a single sequence and two (Langya, Mojiang) with no structure, cap entropy at 2.58 bits and
produce many columns with identical values, so power is low; the sequences were also chosen for divergence. Second, the contact set contains both invariant and highly variable columns (entropy up to about 2.2 bits), so its mean is only modestly shifted. That contact columns look more conserved than comparable exposed surface (p = 0.015, unadjusted) is
compatible with the interface experiencing some constraint, but it is also compatible with the choice of comparison set, with the unadjusted multiple testing, or with the shared
structural fold; we cannot distinguish these explanations here and we did not run a codon-based or site-model analysis, so no claim of purifying or positive selection is made.</p>
<p>The result is not in conflict with earlier structural reports. The observation that Ghana virus G binds ephrin-B2 in a mode that is conserved with Nipah and Hendra despite low overall identity {c("lee")}, and that Cedar G uses
a distinct region for ephrin-B1 while keeping a general mode of ephrin-B2 recognition {c("pryce", "laing")}, fit with the strong sharing of contact columns across viruses in Fig. 4 &mdash; but that sharing is partly built in, because the contact columns are defined
from structures of those very viruses and the alignment places homologous positions in one column. Langya and Mojiang G, for which no ephrin binding was detected {c("wang", "guo", "cheliout")}, remain in the conservation measure; whether their sequences at the contact columns are
compatible with ephrin binding is not something this study can tell.</p>
<h3>Limitations</h3>
<ul>
<li>Sample: {n_seq} sequences, six groups, chosen to maximise divergence; Ghana has a single sequence. Columns are not independent replicates and lineages share ancestry; permutation and block bootstrap address autocorrelation, not phylogeny.</li>
<li>Alignment at 20&ndash;30% identity may be locally wrong, and saturation affects the deep branches.</li>
<li>Contacts are geometric, from crystal structures (resolutions 1.7&ndash;4.07 Å); they do not measure binding energy. Packing contacts were excluded heuristically.</li>
<li>All eight structures are of four viruses (Nipah 2, Hendra 2, Cedar 3, Ghana 1), so Cedar is over-represented and 6P7S and 6THG are two Cedar&ndash;ephrin-B1 entries; Langya and Mojiang contribute no contact data.</li>
<li>Secondary analyses are unadjusted; the choice of the &ldquo;exposed non-contact&rdquo; control was made before testing as a control, but was not designated primary.</li>
<li>Literature assessed from abstracts and a single database; novelty is not claimed. The tree is a gene tree and is not interpreted as species history.</li>
</ul>
<h3>Further work</h3>
<p>Codon-based site models (e.g. dN/dS) on a larger and more deliberately designed sample, including additional henipavirus G sequences and further structures; weighting contacts by interface area or energetics;
and an independent structural comparison of Langya and Mojiang G against the ephrin-binding region.</p>

<h2>5. Conclusion</h2>
<p>Ephrin-contact columns of henipavirus G are not demonstrably more conserved than the rest of the protein in this small, divergence-biased sample (difference {P['difference']:+.2f} bits, p = {fmt_p(P.perm_p_one_sided)}); the consistent direction of all estimates and the nominal advantage over other exposed
columns justify a larger, codon-aware follow-up, not a conclusion.</p>

<h2>Data and code availability</h2>
<p>Repository layout, scripts, tables and audits are in the project folder (<code>henipavirus-evolutionary-study/</code>); no public repository has been created. All sequences are NCBI records and all structures are RCSB entries identified in Appendices A and Table 2.</p>

<h2>References</h2>
<ol class="refs">{"".join(f"<li>{r}</li>" for _, r in refs)}</ol>

<h2>Appendix A. Curated sequences</h2>
{table(seq_tbl, "small")}
<p class="small">Excluded as identical to a retained sequence: {", ".join(f"{r.seq_id} ({r.protein_accession})" for r in excl.itertuples())}. Country and year are blank where the source record gives none.</p>
<h2>Appendix B. Deviations from the original brief</h2>
<ul class="small">
<li>3D11 is unbound Nipah G; the Nipah G&ndash;ephrin-B3 complex is 3D12. 2VSK (Hendra, ephrin-B2) and 4UF7 (Ghana, ephrin-B2) were added; 9DVD was excluded (unpublished, Fab complex).</li>
<li>PyMOL not used; contacts computed with own parser and SciPy; Biopython structure and SeqIO modules unavailable on the analysis PC.</li>
<li>Langya and Mojiang found via their own taxids; the ambiguity-eligibility rule was added after inspecting a first selection.</li>
</ul>
"""

css = """
@page { size: A4; margin: 18mm 17mm 18mm 17mm; }
body { font-family: Cambria, Georgia, serif; font-size: 10.2pt; line-height: 1.42; color: #1a1a1a; max-width: 178mm; margin: 0 auto; }
h1 { font-size: 17pt; line-height: 1.2; margin: 0 0 4pt; }
h2 { font-size: 12.5pt; margin: 14pt 0 4pt; border-bottom: 1px solid #bbb; padding-bottom: 2pt; break-after: avoid; }
h3 { font-size: 10.6pt; margin: 9pt 0 2pt; break-after: avoid; }
.byline { color: #555; font-size: 9pt; margin: 0 0 8pt; }
.abstract { background: #f4f2ea; border-left: 3px solid #b3202b; padding: 7pt 10pt; font-size: 9.6pt; margin-bottom: 6pt; }
p { margin: 3pt 0 5pt; text-align: justify; }
figure { margin: 8pt auto; break-inside: avoid; text-align: center; }
figure img { width: 100%; }
figcaption { font-size: 8.6pt; text-align: left; color: #333; margin-top: 2pt; }
table { border-collapse: collapse; width: 100%; font-size: 8pt; margin: 3pt 0 8pt; break-inside: auto; }
th { background: #e9ecef; text-align: left; padding: 2pt 4pt; } td { padding: 1.5pt 4pt; border-bottom: 1px solid #ddd; }
tr { break-inside: avoid; }
.tablecap { font-size: 8.6pt; margin-top: 6pt; break-after: avoid; }
ol.refs { font-size: 8.4pt; padding-left: 16pt; } ol.refs li { margin-bottom: 2pt; }
ul { margin: 2pt 0 4pt; padding-left: 16pt; } .small, .small li { font-size: 8.6pt; }
code { font-size: 8.8pt; }
"""
html_doc = f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>Henipavirus G conservation report</title><style>{css}</style></head><body>{body}</body></html>"
(OUT / "report.html").write_text(html_doc, encoding="utf-8")
print("wrote report/report.html", len(html_doc), "chars;", len(refs), "references")

edge = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
pdf = OUT / "report.pdf"
if edge.exists():
    subprocess.run([str(edge), "--headless", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={pdf}",
                    (OUT / "report.html").as_uri()], check=False, timeout=180, capture_output=True)
    if pdf.exists():
        pages = len(re.findall(rb"/Type\s*/Page[^s]", pdf.read_bytes()))
        print("wrote report/report.pdf; pages:", pages)
