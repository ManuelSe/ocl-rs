"""Check the graph walk independently of the OCL capture."""

import unittest

from bridge_decode import decode, histogram


class Decoding(unittest.TestCase):
    def setUp(self):
        self.labels = "CN" + "CCCO" + "NNOO" + "ONOC"
        self.edges = []
        for base in (2, 6, 10):
            arm = [0, *range(base, base + 4), 1]
            self.edges.extend(zip(arm, arm[1:]))

    def test_orientations(self):
        group = decode(self.labels, self.edges)
        self.assertIn(self.labels, group)
        self.assertIn("NC" + self.labels[:1:-1], group)
        self.assertNotIn("CN" + self.labels[:1:-1], group)
        self.assertEqual(len(group), 12)
        self.assertEqual(decode("C"*14, self.edges), {"C"*14})
        self.assertNotIn("C"*14, group)

    def test_damage(self):
        for bad in [self.edges[:-1], self.edges + self.edges[:1], [(0, 0)] + self.edges[1:],
                    [(2, 14)] + self.edges[1:]]:
            with self.assertRaises(ValueError):
                decode(self.labels, bad)
        # Keep all degrees but exchange suffixes at different path depths.
        changed = self.edges.copy()
        changed[1], changed[7] = (2, 8), (7, 3)
        with self.assertRaisesRegex(ValueError, "path length"):
            decode(self.labels, changed)
        with self.assertRaisesRegex(ValueError, "junction"):
            decode("O" + self.labels[1:], self.edges)

    def test_distribution(self):
        expected = histogram()
        self.assertEqual(sum(expected.values()), 184251)
        self.assertEqual(expected["13"], 24583)
        self.assertEqual(expected["0"], 1)
        for h in range(27):
            self.assertEqual(expected[str(h)], expected[str(26-h)])


if __name__ == "__main__":
    unittest.main()
