"""Written H and neighbouring atom counts must agree individually at each map."""

import unittest
from grant_hydrogens import literal
from grant_h_compare import discrepancies


class TestHydrogens(unittest.TestCase):
    def test_brackets(self):
        self.assertEqual(literal("[CH3:7][C:1](=[O:6])[OH:5]"), [(1, 0), (5, 1), (6, 0), (7, 3)])
        self.assertEqual(literal("[NH4+:3]"), [(3, 4)])
        self.assertEqual(literal("C[CH2:3]O"), [(3, 2)])

    def test_fields(self):
        for expanded, values in [(False, [5, 2, 2, 0, 0]), (True, [5, 2, 0, 2, 2])]:
            self.assertFalse(discrepancies([[5, 2]], [values], expanded))
            self.assertTrue(discrepancies([[5, 2]], [values], not expanded))
            for j in range(5):
                changed = values.copy()
                changed[j] += 1
                self.assertTrue(discrepancies([[5, 2]], [changed], expanded))

    def test_transposition(self):
        pairs = [[3, 1], [4, 2]]
        observed = [[3, 2, 0, 2, 2], [4, 1, 0, 1, 1]]
        self.assertEqual(len(discrepancies(pairs, observed, True)), 2)
        self.assertTrue(discrepancies(pairs, observed[:1], True))


if __name__ == "__main__":
    unittest.main()
