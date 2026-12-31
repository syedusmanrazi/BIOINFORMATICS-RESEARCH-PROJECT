"""Unit tests for the structure mapping and geometry code (the highest-risk part of the project)."""
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import numpy as np
from structure_utils import (contact_distances, local_align, parse_mmcif, residue_sasa,
                             tokenize_cif)

CIF = """data_TEST
loop_
_entity.id
_entity.pdbx_description
1 'Viral protein'
2 'Ephrin receptor'
#
loop_
_entity_poly.entity_id
_entity_poly.pdbx_seq_one_letter_code_can
1 HHMKAG
2 MW
#
loop_
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.auth_asym_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
ATOM C CA . MET A 1 3 10 ? A 0.0 0.0 0.0 1
ATOM C CB . MET A 1 3 10 ? A 1.5 0.0 0.0 1
ATOM C CA . LYS A 1 4 10 A A 5.0 0.0 0.0 1
ATOM C CA . ALA A 1 5 11 ? A 9.0 0.0 0.0 1
ATOM H H . ALA A 1 5 11 ? A 9.5 0.0 0.0 1
ATOM C CA . MET B 2 1 100 ? B 4.0 3.0 0.0 1
ATOM C CA . TRP B 2 2 101 ? B 30.0 0.0 0.0 1
HETATM O O . HOH C 3 . 500 ? A 1.0 1.0 1.0 1
ATOM C CA . MET A 1 3 10 ? A 99.0 99.0 99.0 2
"""


class StructureTests(unittest.TestCase):
    def setUp(self):
        d = tempfile.mkdtemp()
        self.path = Path(d) / "1ABC.cif"
        self.path.write_text(CIF, encoding="utf-8")
        self.s = parse_mmcif(self.path)

    def test_quoted_values_and_loops(self):
        self.assertEqual(self.s.entity_desc["1"], "Viral protein")
        self.assertEqual(self.s.entity_seq["1"], "HHMKAG")

    def test_hydrogens_waters_and_extra_models_excluded(self):
        self.assertEqual(len(self.s.coords), 6)          # 7 ATOM rows - 1 H; HETATM and model 2 dropped
        self.assertNotIn("C", self.s.residues.get("C", []) and ["C"] or [])

    def test_insertion_code_is_a_separate_residue(self):
        ids = [r.pdb_id for r in self.s.residues["A"]]
        self.assertEqual(ids, ["10", "10A", "11"])

    def test_label_seq_id_preserved(self):
        self.assertEqual([r.label_seq for r in self.s.residues["A"]], [3, 4, 5])

    def test_min_distance_is_between_closest_heavy_atoms(self):
        d = contact_distances(self.s, "A", "B")
        self.assertAlmostEqual(d[1], math.hypot(1.0, 3.0), places=6)   # 10A at (5,0,0) -> (4,3,0)
        self.assertGreater(d[2], 4.5)

    def test_local_align_finds_offset_and_ignores_tag(self):
        ref = "MSDKLIEQRPVWNGTAYHFC" * 3
        construct = "GSHHHH" + ref[10:40]
        pairs, score, ident = local_align(construct, ref)
        self.assertEqual(pairs[7], 11)          # construct residue 7 = ref residue 11
        self.assertEqual(len(pairs), 30)
        self.assertEqual(ident, 1.0)
        self.assertNotIn(1, pairs)              # tag residues are left unmapped

    def test_local_align_tolerates_substitution(self):
        ref = "MSDKLIEQRPVWNGTAYHFC"
        construct = ref[:9] + "A" + ref[10:]
        pairs, _, ident = local_align(construct, ref)
        self.assertEqual(len(pairs), 20)
        self.assertAlmostEqual(ident, 19 / 20)

    def test_isolated_atom_sasa_is_sphere_area(self):
        from structure_utils import Structure, Residue, PROBE
        res = Residue("A", 1, "", 1, "ALA", "A", [0])
        st = Structure("X", np.array([[0.0, 0.0, 0.0]]), ["C"], [("A", 0)], {"A": [res]}, {}, {}, {})
        area = residue_sasa(st, "A")[0]
        self.assertAlmostEqual(area, 4 * math.pi * (1.7 + PROBE) ** 2, places=3)


if __name__ == "__main__":
    unittest.main()
