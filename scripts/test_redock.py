"""Adversarial changes to graph matching and pose summaries."""

import unittest
from redock_compare import ligand, compare, summarize


def example(q):
    xyz = [(float(i), i * i / 10.0, -float(i)) for i in range(9)]
    atoms = [
        [6 if i < 7 else 7, q if i == 7 else 0, [0, 1, 1, 1, 1, 1, 0, 1 + q, 2][i], *xyz[i]]
        for i in range(9)
    ]
    edges = [[i, (i + 1) % 6, 1 + i % 2] for i in range(6)] + [[0, 6, 1], [6, 7, 2], [6, 8, 1]]
    return xyz, [atoms, edges]


class TestPose(unittest.TestCase):
    def test_exhaustive(self):
        from redock_audit import exhaustive

        for q in (0, 1):
            xyz, g = example(q)
            atoms, edges = g
            for offset in range(9):
                reordered = atoms[offset:] + atoms[:offset]
                graph = [reordered, [[(b - offset) % 9, (a - offset) % 9, w] for a, b, w in edges]]
                self.assertEqual(exhaustive(xyz, graph, q), (0.0, 0.0))
            atoms[7][3:], atoms[8][3:] = atoms[8][3:], atoms[7][3:]
            a, b = exhaustive(xyz, g, q)
            self.assertGreater(a, 0.0)
            self.assertEqual(b, 0.0 if q else a)
            edges.pop()
            with self.assertRaises(ValueError):
                exhaustive(xyz, g, q)

    def test_paired(self):
        from redock_compare import contrast

        values = {
            "parent-default-pdb-0-CHEMPLP-0": [[0, 3, 3]],
            "ordered-default-pdb-0-CHEMPLP-0": [[0, 2, 2]],
            "parent-default-cif-0-CHEMPLP-0": [[0, 3, 1]],
            "parent-default-cif-0-CHEMPLP-12": [[0, 3, 1]],
        }
        data = contrast(values)
        self.assertEqual(data["peptides"]["closer"], 1)
        self.assertEqual(data["frame"]["farther"], 1)
        self.assertEqual(data["steps"]["equivalent"], 1)
        self.assertEqual(data["steps"]["pairs"], 1)

    def test_frame(self):
        xyz, g = example(0)
        for row in g[0]:
            row[4] *= -1
            row[5] *= -1
        self.assertEqual(compare(xyz, ligand(g, 0, "pdb", False), 0), (0.0, 0.0))
        for row in g[0]:
            row[3] += 3
            row[4] += 4
        self.assertEqual(compare(xyz, ligand(g, 0, "pdb", False), 0), (5.0, 5.0))

    def test_symmetry(self):
        for q in (0, 1):
            xyz, g = example(q)
            atoms, edges = g
            for i, j in ((1, 5), (2, 4)):
                atoms[i][3:], atoms[j][3:] = atoms[j][3:], atoms[i][3:]
            self.assertEqual(compare(xyz, ligand(g, q, "cif", False), q), (0.0, 0.0))
            atoms[7][3:], atoms[8][3:] = atoms[8][3:], atoms[7][3:]
            strict, relaxed = compare(xyz, ligand(g, q, "cif", False), q)
            self.assertGreater(strict, 0)
            self.assertEqual(relaxed, 0 if q else strict)

    def test_graph(self):
        for i in range(4):
            xyz, (atoms, edges) = example(1)
            if i == 0:
                atoms[7][1] = 0
            if i == 1:
                edges[-1][2] = 2
            if i == 2:
                edges[0][1] = 2
            if i == 3:
                atoms[0][4] = float("nan")
            with self.assertRaises(ValueError):
                ligand([atoms, edges], 1, "cif", False)

    def test_best(self):
        r = summarize([[[1, 3, 3], [2, 1, 1]], [[1, 4, 2], [2, 5, 5]]])
        self.assertEqual((r["first"], r["strict"], r["anyRank"], r["closerLater"]), (1, 0, 2, 1))


if __name__ == "__main__":
    unittest.main()
