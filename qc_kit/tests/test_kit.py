"""Unit tests that need no external data: synthetic receptor / ligand fixtures."""
from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path

from qc_kit.box_geometry import box_geometry
from qc_kit.io_utils import parse_pdbqt, select_site
from qc_kit.pose_rmsd import pose_rmsd

RECEPTOR = """\
ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00  0.00           N
ATOM      2  CA  ALA A   1      10.000  10.000  12.000  1.00  0.00           C
ATOM      3  C   ALA A   1      10.000  10.000  14.000  1.00  0.00           C
ATOM      4  O   ALA A   1      10.000  10.000  16.000  1.00  0.00           O
ATOM      5  CB  ALA A   1      12.000  10.000  12.000  1.00  0.00           C
HETATM    6  C1  LIG A 900      10.000  10.000  12.000  1.00  0.00           C
HETATM    7  O1  LIG A 900      12.500  10.000  12.000  1.00  0.00           O
END
"""

LIGAND = """\
HETATM    1  C1  LIG A 900      10.000  10.000  12.000  1.00  0.00           C
HETATM    2  O1  LIG A 900      12.500  10.000  12.000  1.00  0.00           O
END
"""


class GeometryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.rec = self.dir / "rec.pdbqt"
        self.rec.write_text(RECEPTOR.replace("           N", "           N "), encoding="utf-8")
        self.lig = self.dir / "lig.pdb"
        self.lig.write_text(LIGAND, encoding="utf-8")

    def tearDown(self):
        self.tmp.cleanup()

    def test_centre_and_cover(self):
        rec = parse_pdbqt(self.rec)
        self.assertEqual(len(rec), 7)
        site = select_site(parse_pdbqt(self.rec), ["LIG"])  # same parser works for PDB cols
        geo = box_geometry(self.rec, site, box_size=30)
        # receptor atoms span x=10..12, y=10, z=10..16 -> centroid (10.667, 10, 12.667)
        self.assertAlmostEqual(geo["centre_x"], 10.643, places=2)
        self.assertAlmostEqual(geo["centre_z"], 12.571, places=2)
        # 5 heavy + 2 ligand heavy; all within 15 A
        self.assertEqual(geo["cover_pct"], 100.0)
        self.assertAlmostEqual(geo["site_d"], 0.834, places=2)
        self.assertAlmostEqual(geo["site_max"], 1.943, places=2)
        self.assertTrue(geo["in_box"])

    def test_undefined_without_site(self):
        geo = box_geometry(self.rec, None)
        self.assertIsNone(geo["site_d"])
        self.assertIn("undefined", geo["judgement"])


class PoseTests(unittest.TestCase):
    def test_shifted_copy_rmsd_one_angstrom(self):
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
        except Exception:
            self.skipTest("RDKit not installed")
        m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        AllChem.EmbedMolecule(m, randomSeed=7)
        a = self._write(m, Path(tempfile.mkdtemp()) / "ref.sdf")
        conf = m.GetConformer()
        for i in range(m.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (p.x + 1.0, p.y, p.z))
        b = self._write(m, Path(tempfile.mkdtemp()) / "pose.sdf")
        r = pose_rmsd(str(b), str(a))
        self.assertIsNotNone(r["rmsd_sym"])
        self.assertAlmostEqual(r["rmsd_sym"], 1.0, places=2)
        self.assertAlmostEqual(r["rmsd_raw"], 1.0, places=2)

    @staticmethod
    def _write(mol, path):
        from rdkit import Chem
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(Chem.MolToMolBlock(mol) + "\n$$$$\n")
        return path


if __name__ == "__main__":
    unittest.main(verbosity=2)
