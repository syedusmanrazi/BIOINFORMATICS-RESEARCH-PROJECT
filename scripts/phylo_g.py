"""Stage D - maximum-likelihood protein phylogeny of the curated G proteins (IQ-TREE 2).

Runs (all with a fixed seed, 4 threads)
  primary  : full L-INS-i alignment, ModelFinder (-m MFP, BIC), 1000 UFBoot2 + 1000 SH-aLRT
  trimmed  : only columns with <=50% gaps (the same rule used for conservation statistics)
  lg_g4    : primary alignment under LG+G4, to see whether the topology depends on the
             model ModelFinder picked
Topologies are compared with IQ-TREE's Robinson-Foulds distance (--rf).

The tree is unrooted in the likelihood analysis; for display it is midpoint-rooted, which is
a drawing convention and is labelled as such. No outgroup was sampled.

Outputs: results/trees/<run>/..., results/trees/g_protein_ml.treefile (primary, Newick),
results/tables/phylogeny_summary.md, results/figures/fig01_ml_tree.(png|pdf)
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

import style
from fasta_io import read_fasta, write_fasta
from msa_utils import gap_fraction, read_alignment
from tools import run_iqtree

ROOT = Path(__file__).resolve().parents[1]
CURATED = ROOT / "data" / "curated"
META = ROOT / "data" / "metadata"
TREES = ROOT / "results" / "trees"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
SEED = "20261231"


# ---------------------------------------------------------------- Newick handling
class Node:
    def __init__(self, name: str = "", length: float = 0.0, support: str = "") -> None:
        self.name, self.length, self.support = name, length, support
        self.children: list[Node] = []
        self.parent: Node | None = None

    def leaves(self) -> list["Node"]:
        return [self] if not self.children else [x for c in self.children for x in c.leaves()]


def parse_newick(text: str) -> Node:
    text = text.strip().rstrip(";")
    pos = 0

    def read_label() -> str:
        nonlocal pos
        m = re.compile(r"[^,():;]*").match(text, pos)
        pos = m.end()
        return m.group(0)

    def read_length() -> float:
        nonlocal pos
        if pos < len(text) and text[pos] == ":":
            pos += 1
            m = re.compile(r"[-+0-9.eE]+").match(text, pos)
            pos = m.end()
            return float(m.group(0))
        return 0.0

    def subtree() -> Node:
        nonlocal pos
        node = Node()
        if text[pos] == "(":
            pos += 1
            while True:
                child = subtree()
                child.parent = node
                node.children.append(child)
                if text[pos] == ",":
                    pos += 1
                    continue
                break
            assert text[pos] == ")", f"malformed Newick at {pos}"
            pos += 1
            node.support = read_label()
        else:
            node.name = read_label()
        node.length = read_length()
        return node

    return subtree()


def midpoint_root(root: Node) -> Node:
    """Midpoint-root an (arbitrarily rooted) tree; display convention only.

    The tree is treated as undirected. Edge support belongs to the edge above each internal
    node in Newick, so it is carried on the edge; a rerooted edge keeps its support on the
    side nearer the original child.
    """
    adj: dict[int, list[tuple[int, float, str]]] = {}
    nodes: dict[int, Node] = {}

    def walk(n: Node) -> None:
        nodes[id(n)] = n
        adj.setdefault(id(n), [])
        for c in n.children:
            adj[id(n)].append((id(c), c.length, c.support))
            adj.setdefault(id(c), []).append((id(n), c.length, c.support))
            walk(c)
    walk(root)
    leaf_ids = [i for i, n in nodes.items() if not n.children]

    def dist_from(src: int) -> dict[int, float]:
        out, stack = {src: 0.0}, [src]
        while stack:
            u = stack.pop()
            for v, w, _ in adj[u]:
                if v not in out:
                    out[v] = out[u] + w
                    stack.append(v)
        return out

    d0 = dist_from(leaf_ids[0])
    a = max(leaf_ids, key=lambda i: d0[i])
    da = dist_from(a)
    b = max(leaf_ids, key=lambda i: da[i])
    half = da[b] / 2.0

    # path from a to b
    prev = {a: None}
    stack = [a]
    while stack:
        u = stack.pop()
        for v, _, _ in adj[u]:
            if v not in prev:
                prev[v] = u
                stack.append(v)
    path, n = [], b
    while n is not None:
        path.append(n)
        n = prev[n]
    path.reverse()  # a ... b
    acc = 0.0
    for u, v in zip(path, path[1:]):
        w, sup = next((w, s) for x, w, s in adj[u] if x == v)
        if acc + w >= half - 1e-12:
            frac = half - acc
            break
        acc += w
    new_root = Node()
    new_nodes = {id(new_root): new_root}

    def build(cur: int, came: int, node: Node) -> None:
        for nxt, w, s in adj[cur]:
            if nxt == came:
                continue
            if (cur == u and nxt == v) or (cur == v and nxt == u):
                continue  # the split edge is handled at the new root
            child = Node(nodes[nxt].name, w, s)
            child.parent = node
            node.children.append(child)
            build(nxt, cur, child)

    left, right = Node(nodes[u].name, frac, sup), Node(nodes[v].name, w - frac, "")
    for side, orig in ((left, u), (right, v)):
        side.parent = new_root
        new_root.children.append(side)
    build(u, v, left)
    build(v, u, right)
    return new_root


def layout(root: Node) -> dict[int, tuple[float, float]]:
    xy: dict[int, tuple[float, float]] = {}
    leaves = root.leaves()
    ypos = {id(l): i for i, l in enumerate(leaves)}

    def place(n: Node, depth: float) -> float:
        if not n.children:
            xy[id(n)] = (depth, ypos[id(n)])
            return ypos[id(n)]
        ys = [place(c, depth + c.length) for c in n.children]
        xy[id(n)] = (depth, sum(ys) / len(ys))
        return xy[id(n)][1]

    place(root, 0.0)
    return xy


# ---------------------------------------------------------------- pipeline
def iqtree_run(name: str, aln: Path, extra: list[str]) -> Path:
    out = TREES / name
    out.mkdir(parents=True, exist_ok=True)
    shutil.copy(aln, out / aln.name)
    run_iqtree(["-s", aln.name, "--prefix", f"{name}", "-T", "4", "--seed", SEED, "-redo", *extra], cwd=out)
    return out


def iqtree_field(report: Path, pattern: str) -> str:
    m = re.search(pattern, report.read_text(encoding="utf-8"))
    return m.group(1).strip() if m else "not found"


def main() -> int:
    for d in (TREES, TABLES, FIGS):
        d.mkdir(parents=True, exist_ok=True)
    style.apply()

    aln = CURATED / "g_alignment.fasta"
    ids, seqs = read_alignment(aln)
    keep = [c for c, g in enumerate(gap_fraction(seqs)) if g <= 0.5]
    trimmed = CURATED / "g_alignment_trimmed50.fasta"
    write_fasta(trimmed, ((i, "", "".join(s[c] for c in keep)) for i, s in zip(ids, seqs)))
    print(f"trimmed alignment keeps {len(keep)} of {len(seqs[0])} columns")

    prim = iqtree_run("primary", aln, ["-m", "MFP", "-B", "1000", "--alrt", "1000"])
    trim = iqtree_run("trimmed", trimmed, ["-m", "MFP", "-B", "1000", "--alrt", "1000"])
    lg = iqtree_run("lg_g4", aln, ["-m", "LG+G4", "-B", "1000", "--alrt", "1000"])

    shutil.copy(prim / "primary.treefile", TREES / "g_protein_ml.treefile")

    def rf(a: Path, b: Path, label: str) -> str:
        work = TREES / "rf" / label
        work.mkdir(parents=True, exist_ok=True)
        shutil.copy(a, work / "a.tre"); shutil.copy(b, work / "b.tre")
        # IQ-TREE 2 syntax: iqtree2 -t a.tre --tree-dist b.tre
        run_iqtree(["-t", "a.tre", "--tree-dist", "b.tre", "--prefix", "rf", "-redo"], cwd=work)
        text = (work / "rf.rfdist").read_text(encoding="utf-8") if (work / "rf.rfdist").exists() else ""
        tokens = text.split()
        # file format: "<n_trees> <n_trees>" then "Tree0 <distance>"; distance 0 = identical topology
        return f"{tokens[-1]} (0 = identical unrooted topology)" if tokens else "no rfdist file written"

    rf_trim = rf(prim / "primary.treefile", trim / "trimmed.treefile", "trim")
    rf_lg = rf(prim / "primary.treefile", lg / "lg_g4.treefile", "lg")

    rows = []
    for label, d in (("primary (full alignment, ModelFinder)", prim), ("trimmed (<=50% gaps)", trim),
                     ("LG+G4 on full alignment", lg)):
        rep = d / f"{d.name}.iqtree"
        rows.append((label,
                     iqtree_field(rep, r"Best-fit model according to BIC:\s*(\S+)") if "LG+G4" not in label
                     else "LG+G4 (fixed)",
                     iqtree_field(rep, r"Log-likelihood of the tree:\s*(\S+)"),
                     iqtree_field(rep, r"Number of parsimony informative sites:\s*(\d+)"),
                     iqtree_field(rep, r"Gamma shape alpha:\s*(\S+)")))

    tree_text = (TREES / "g_protein_ml.treefile").read_text(encoding="utf-8")
    supports = re.findall(r"\)([0-9.]+)/([0-9.]+):", tree_text)
    lines = ["# Phylogeny summary", "",
             "IQ-TREE multicore 2.4.0; seed " + SEED + "; 4 threads.", "",
             "| Run | Model | Log-likelihood | Parsimony-informative sites | Gamma alpha |",
             "|---|---|---|---|---|"]
    lines += [f"| {a} | {b} | {c} | {d} | {e} |" for a, b, c, d, e in rows]
    lines += ["", "Branch support: SH-aLRT (1000 replicates) / ultrafast bootstrap UFBoot2 (1000 replicates).",
              "Conventional thresholds: SH-aLRT >= 80 and UFBoot >= 95 count as well supported.", "",
              f"Internal branches: {len(supports)}; "
              f"well supported (aLRT>=80 and UFBoot>=95): "
              f"{sum(float(a) >= 80 and float(b) >= 95 for a, b in supports)}.", "",
              f"Robinson-Foulds, primary vs trimmed alignment: {rf_trim}", "",
              f"Robinson-Foulds, primary vs LG+G4: {rf_lg}"]
    (TABLES / "phylogeny_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))

    # ---------------- figure
    manifest = pd.read_csv(META / "master_manifest.csv").set_index("seq_id")
    root = midpoint_root(parse_newick(tree_text))
    xy = layout(root)
    leaves = root.leaves()
    fig, ax = plt.subplots(figsize=(8.6, 5.6))
    max_x = max(x for x, _ in xy.values())

    def draw(n: Node) -> None:
        x, y = xy[id(n)]
        if not n.children:
            return
        ys = [xy[id(c)][1] for c in n.children]
        ax.plot([x, x], [min(ys), max(ys)], color=style.INK, lw=1)
        for c in n.children:
            cx, cy = xy[id(c)]
            ax.plot([x, cx], [cy, cy], color=style.INK, lw=1)
            if c.children and c.support and c.length >= 0.02:
                try:
                    a_, b_ = (float(v) for v in c.support.split("/"))
                except ValueError:
                    a_ = b_ = float("nan")
                strong = a_ >= 80 and b_ >= 95
                ax.text((x + cx) / 2, cy - 0.12, f"{a_:.0f}/{b_:.0f}", fontsize=6.8, ha="center", va="bottom",
                        color=style.INK if strong else style.CONTACT,
                        fontweight="bold" if strong else "normal")
            draw(c)
    draw(root)
    for leaf in leaves:
        x, y = xy[id(leaf)]
        sp = manifest.loc[leaf.name, "species"]
        ax.plot(x, y, "o", color=style.SPECIES_COLOURS[sp], ms=6, zorder=4)
        ax.text(x + 0.04, y, f"{leaf.name}  {manifest.loc[leaf.name, 'protein_accession']}",
                va="center", fontsize=7.6, color=style.INK)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Substitutions per site (amino acid, FLU+G4 model)")
    ax.set_xlim(-0.05, max_x * 1.28)
    ax.plot([0, 0.5], [-1.2, -1.2], color=style.INK, lw=2); ax.text(0.25, -1.0, "0.5", ha="center", fontsize=7)
    ax.set_ylim(-1.6, len(leaves) - 0.4)
    handles = [plt.Line2D([], [], marker="o", ls="", color=style.SPECIES_COLOURS[s], label=s)
               for s in style.SPECIES_ORDER]
    ax.legend(handles=handles, loc="upper center", fontsize=7.8, ncol=6, bbox_to_anchor=(0.5, -0.16))
    ax.set_title("Figure 1. Maximum-likelihood tree of henipavirus G proteins (midpoint-rooted for display)",
                 loc="left", fontsize=10, pad=18)
    ax.text(0.0, 1.0, "Branch labels: SH-aLRT / UFBoot2 (%). Dark = aLRT>=80 and UFBoot>=95; red = weaker. "
            "Labels shown for branches >=0.02.", transform=ax.transAxes, fontsize=7, color=style.MUTED, va="bottom")
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"fig01_ml_tree.{ext}")
    plt.close(fig)
    print("figure written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
