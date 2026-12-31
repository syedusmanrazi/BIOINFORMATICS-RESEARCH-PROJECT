"""Structure utilities: mmCIF parsing, local sequence alignment, solvent accessibility.

Written because Bio.PDB cannot be imported on this machine (Windows Application Control blocks
its compiled extensions; see README). Only the mmCIF features needed here are implemented:
the _atom_site loop, polymer entity sequences, and entity descriptions. Everything uses the
standard library, NumPy and SciPy.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M",
}
# Theoretical maximum accessible surface area (A^2), Tien et al. (2013), used for relative ASA.
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0, "Q": 225.0, "E": 223.0, "G": 104.0,
    "H": 224.0, "I": 197.0, "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0, "S": 155.0,
    "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}
VDW_RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "SE": 1.90}
PROBE = 1.4


# --------------------------------------------------------------------------- CIF tokenising
def tokenize_cif(text: str) -> list[str]:
    """Split CIF text into tokens, honouring 'single', "double" quotes and ;text blocks;."""
    tokens: list[str] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            block = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                block.append(lines[i])
                i += 1
            tokens.append("\n".join(block))
            i += 1
            continue
        if line.startswith("#"):
            i += 1
            continue
        pos, n = 0, len(line)
        while pos < n:
            ch = line[pos]
            if ch.isspace():
                pos += 1
            elif ch in "'\"":
                end = pos + 1
                while end < n and not (line[end] == ch and (end + 1 == n or line[end + 1].isspace())):
                    end += 1
                tokens.append(line[pos + 1:end])
                pos = end + 1
            else:
                end = pos
                while end < n and not line[end].isspace():
                    end += 1
                tokens.append(line[pos:end])
                pos = end
        i += 1
    return tokens


def read_loop(tokens: list[str], category: str) -> list[dict[str, str]]:
    """Return rows of a looped category (e.g. '_atom_site'), or [] if it is not a loop."""
    prefix = category + "."
    for k, tok in enumerate(tokens):
        if tok != "loop_":
            continue
        j = k + 1
        names = []
        while j < len(tokens) and tokens[j].startswith("_"):
            names.append(tokens[j])
            j += 1
        if names and names[0].startswith(prefix):
            width = len(names)
            data = []
            while j < len(tokens) and not tokens[j].startswith(("_", "loop_", "data_")):
                data.append(tokens[j])
                j += 1
            fields = [n[len(prefix):] for n in names]
            return [dict(zip(fields, data[r:r + width])) for r in range(0, len(data) - width + 1, width)]
    return []


def read_pairs(tokens: list[str], category: str) -> dict[str, str]:
    """Return key/value items of a non-looped category."""
    prefix = category + "."
    out = {}
    for k, tok in enumerate(tokens[:-1]):
        if tok.startswith(prefix) and k > 0 and tokens[k - 1] != "loop_":
            out[tok[len(prefix):]] = tokens[k + 1]
    return out


# --------------------------------------------------------------------------- structure model
@dataclass
class Residue:
    chain: str            # author chain id
    auth_seq: int         # author residue number
    ins_code: str         # insertion code ('' if none)
    label_seq: int        # index in the entity SEQRES (1-based, includes unresolved residues)
    comp: str             # three-letter code
    aa: str               # one-letter
    atom_idx: list[int] = field(default_factory=list)

    @property
    def pdb_id(self) -> str:
        return f"{self.auth_seq}{self.ins_code}"


@dataclass
class Structure:
    pdb_id: str
    coords: np.ndarray                       # (N, 3) heavy atoms of ATOM records, model 1
    elements: list[str]
    atom_residue: list[tuple[str, int]]      # per atom: (chain, residue index within chain list)
    residues: dict[str, list[Residue]]       # chain -> ordered residues
    chain_entity: dict[str, str]             # author chain -> entity id
    entity_desc: dict[str, str]              # entity id -> description
    entity_seq: dict[str, str]               # entity id -> one-letter SEQRES (canonical)


def parse_mmcif(path: str | Path) -> Structure:
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    tokens = tokenize_cif(text)
    atoms = read_loop(tokens, "_atom_site")
    if not atoms:
        raise ValueError(f"{path}: no _atom_site loop found")

    entity_rows = read_loop(tokens, "_entity")
    poly_rows = read_loop(tokens, "_entity_poly")
    entity_desc = {r["id"]: r.get("pdbx_description", "") for r in entity_rows}
    entity_seq = {r["entity_id"]: re.sub(r"\s+", "", r.get("pdbx_seq_one_letter_code_can", ""))
                  for r in poly_rows}
    if not entity_rows:  # single-entity files use key/value form
        kv = read_pairs(tokens, "_entity")
        if kv:
            entity_desc = {kv.get("id", "1"): kv.get("pdbx_description", "")}
    if not poly_rows:
        kv = read_pairs(tokens, "_entity_poly")
        if kv:
            entity_seq = {kv.get("entity_id", "1"): re.sub(r"\s+", "", kv.get("pdbx_seq_one_letter_code_can", ""))}

    coords, elements, atom_residue = [], [], []
    residues: dict[str, list[Residue]] = {}
    chain_entity: dict[str, str] = {}
    key_to_index: dict[tuple, int] = {}
    model = None
    for a in atoms:
        if a["group_PDB"] != "ATOM":
            continue
        m = a.get("pdbx_PDB_model_num", "1")
        model = model or m
        if m != model:
            continue
        if a.get("label_alt_id", ".") not in (".", "?", "A"):
            continue
        el = a["type_symbol"].upper()
        if el in ("H", "D"):
            continue
        chain = a["auth_asym_id"]
        ins = a.get("pdbx_PDB_ins_code", "?")
        ins = "" if ins in ("?", ".") else ins
        key = (chain, int(a["auth_seq_id"]), ins)
        chain_entity.setdefault(chain, a["label_entity_id"])
        lst = residues.setdefault(chain, [])
        if key not in key_to_index:
            comp = a["label_comp_id"]
            lst.append(Residue(chain, int(a["auth_seq_id"]), ins, int(a["label_seq_id"]), comp,
                               THREE_TO_ONE.get(comp, "X")))
            key_to_index[key] = len(lst) - 1
        ridx = key_to_index[key]
        lst[ridx].atom_idx.append(len(coords))
        coords.append((float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"])))
        elements.append(el)
        atom_residue.append((chain, ridx))
    return Structure(Path(path).stem.upper(), np.array(coords), elements, atom_residue, residues,
                     chain_entity, entity_desc, entity_seq)


# --------------------------------------------------------------------------- alignment
def local_align(query: str, ref: str, match: int = 3, mismatch: int = -1, gap: int = -4
                ) -> tuple[dict[int, int], int, float]:
    """Smith-Waterman with a linear gap penalty.

    Returns ({query index (1-based): ref index (1-based)} for aligned residue pairs, score,
    identity over aligned pairs). Used to place a crystallised construct (which may carry tags
    or engineered changes) onto the full-length reference sequence.
    """
    m, n = len(query), len(ref)
    H = np.zeros((m + 1, n + 1), dtype=np.int32)
    ref_arr = np.frombuffer(ref.encode(), dtype=np.uint8)
    for i in range(1, m + 1):
        sub = np.where(ref_arr == ord(query[i - 1]), match, mismatch)
        diag = H[i - 1, :-1] + sub
        up = H[i - 1, 1:] + gap
        row = np.maximum(np.maximum(diag, up), 0)
        # left gaps are sequential dependencies: resolve with a running pass
        cur = np.zeros(n + 1, dtype=np.int32)
        for j in range(1, n + 1):
            v = row[j - 1]
            left = cur[j - 1] + gap
            cur[j] = v if v > left else left
            if cur[j] < 0:
                cur[j] = 0
        H[i] = cur
    i, j = np.unravel_index(int(np.argmax(H)), H.shape)
    score = int(H[i, j])
    pairs: dict[int, int] = {}
    while i > 0 and j > 0 and H[i, j] > 0:
        s = match if query[i - 1] == ref[j - 1] else mismatch
        if H[i, j] == H[i - 1, j - 1] + s:
            pairs[i] = j
            i, j = i - 1, j - 1
        elif H[i, j] == H[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
    ident = sum(query[q - 1] == ref[r - 1] for q, r in pairs.items()) / max(len(pairs), 1)
    return pairs, score, ident


# --------------------------------------------------------------------------- geometry
def contact_distances(struct: Structure, chain_a: str, chain_b: str) -> dict[int, float]:
    """For every residue of chain_a: minimum heavy-atom distance to any atom of chain_b."""
    idx_b = [i for i, (c, _) in enumerate(struct.atom_residue) if c == chain_b]
    tree = cKDTree(struct.coords[idx_b])
    out: dict[int, float] = {}
    for ridx, res in enumerate(struct.residues[chain_a]):
        d, _ = tree.query(struct.coords[res.atom_idx])
        out[ridx] = float(d.min())
    return out


def count_atom_contacts(struct: Structure, chain_a: str, chain_b: str, cutoff: float) -> int:
    ia = [i for i, (c, _) in enumerate(struct.atom_residue) if c == chain_a]
    ib = [i for i, (c, _) in enumerate(struct.atom_residue) if c == chain_b]
    ta, tb = cKDTree(struct.coords[ia]), cKDTree(struct.coords[ib])
    return int(ta.count_neighbors(tb, cutoff))


def _sphere_points(n: int = 960) -> np.ndarray:
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    theta = np.pi * (1 + 5 ** 0.5) * k
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def residue_sasa(struct: Structure, chain: str) -> list[float]:
    """Shrake-Rupley solvent accessible surface area (A^2) per residue of one chain, computed on
    that chain alone (receptor and other chains deliberately ignored: the question is which
    residues are exposed on the unbound G protein)."""
    idx = [i for i, (c, _) in enumerate(struct.atom_residue) if c == chain]
    xyz = struct.coords[idx]
    radii = np.array([VDW_RADIUS.get(struct.elements[i], 1.7) for i in idx]) + PROBE
    tree = cKDTree(xyz)
    sphere = _sphere_points()
    atom_area = np.zeros(len(idx))
    max_r = radii.max()
    for a in range(len(idx)):
        pts = xyz[a] + radii[a] * sphere
        neigh = tree.query_ball_point(xyz[a], radii[a] + max_r)
        neigh = [k for k in neigh if k != a]
        free = np.ones(len(pts), dtype=bool)
        for k in neigh:
            free &= np.linalg.norm(pts - xyz[k], axis=1) >= radii[k]
        atom_area[a] = 4 * np.pi * radii[a] ** 2 * free.mean()
    per_res = [0.0] * len(struct.residues[chain])
    for local, i in enumerate(idx):
        per_res[struct.atom_residue[i][1]] += atom_area[local]
    return per_res
