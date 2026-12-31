"""Unambiguous members, backtracking and ring closure controls."""

import unittest
from rdkit import Chem
from carbonyl_panel import counts
from carbonyl_reference import matches, patterns


class Types(unittest.TestCase):
    def check(self, s, expected, walk=None, linear=None):
        mol = Chem.MolFromSmiles(s, sanitize=False)
        mol.UpdatePropertyCache()
        mol = Chem.AddHs(mol)
        z = [a.GetAtomicNum() for a in mol.GetAtoms()]
        edges = [
            (b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble()))
            for b in mol.GetBonds()
        ]
        self.assertEqual(counts(z, edges), expected)
        self.assertEqual(matches(mol, patterns()), expected)
        self.assertEqual(
            counts(z, edges, require_single=False), walk if walk is not None else expected
        )
        self.assertEqual(
            matches(mol, patterns(recursive=False)), linear if linear is not None else expected
        )

    def test_distinct(self):
        self.check("CC(=O)N=CC", [(0x294, 1)], walk=[(0x290, 1)])
        self.check("CC=NC=O", [(0x29C, 1)], walk=[(0x298, 1)])
        self.check("O=C1N(C)C1=O", [(0x290, 2)], linear=[(0x294, 2)])

    def test_controls(self):
        self.check("CC(=O)NC(=O)C", [(0x290, 2)])
        self.check("CC(=O)NC=C", [(0x294, 1)])
        self.check("CC(=O)C", [])
        self.check("[13CH3]OC(=O)SC", [(0x285, 1)])
        self.check("ClC(=O)Br", [(0x28A, 1)])
        self.check("OC(=O)OC(=O)C", [(0x284, 1), (0x291, 1)])
        self.check("N[13C](=O)N", [(0x280, 1)])

    def test_invalid_graph(self):
        self.assertIsNone(counts([6, 8], [(0, 1, 2)]))
        for e in [[(0, 1, 1), (1, 0, 1)], [(1, 1, 1)], [(0, 1, 0)]]:
            with self.assertRaises(ValueError):
                counts([6, 8], e)


if __name__ == "__main__":
    unittest.main()
