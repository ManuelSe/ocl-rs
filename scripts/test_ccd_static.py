"""Static MMFF94s probes with known amide and zero-term controls."""

from unittest import TestCase, main

from ccd_static import Chem, helpers, static_terms


class Static(TestCase):
    def test_amide(self):
        # CCNC=O, torsion rows 131 and 133, plane key 1-10-3-28.
        molecule = Chem.AddHs(Chem.MolFromSmiles("CCNC=O"))
        adj = [{n.GetIdx() for n in a.GetNeighbors()} for a in molecule.GetAtoms()]
        for name, carbon, hydrogen, oop in (
            ("MMFF94", (-1.027, 0.694, 0.948), (0.552, -0.380, 0.326), -0.02),
            ("MMFF94s", (-0.884, 0.578, 0.818), (0.750, -0.404, 0.369), 0.015),
        ):
            p = helpers.MMFFGetMoleculeProperties(molecule, mmffVariant=name)
            ts, ps = static_terms(molecule, p, adj)
            self.assertEqual(ts[0, 1, 2, 3], carbon)
            self.assertEqual(ts[0, 1, 2, 10], hydrogen)
            self.assertEqual(
                {k: v for k, v in ps.items() if k[1] == 2},
                {k: (oop,) for k in ((1, 2, 3, 10), (1, 2, 10, 3), (3, 2, 10, 1))},
            )

    def test_suppression(self):
        class Tiny:
            def GetMMFFTorsionParams(self, mol, *path):
                return (0, 0.001, -0.001, mol)

        adj = [{1}, {0, 2}, {1, 3}, {2}]
        self.assertEqual(static_terms(0.0, Tiny(), adj), ({}, {}))
        self.assertEqual(
            static_terms(-0.002, Tiny(), adj),
            ({(0, 1, 2, 3): (0.001, -0.001, -0.002)}, {}),
        )


if __name__ == "__main__":
    main()
