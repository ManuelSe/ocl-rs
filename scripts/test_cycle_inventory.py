"""Hand-counted controls for the development projection ring comparison."""

import unittest

from cycle_inventory import check, graph, normalize
from ring_walk import distances


class CycleTests(unittest.TestCase):
    def setUp(self):
        # Two triangles share edge 0-2. Hydrogen 4 is omitted in the projection.
        self.bonds = [[0, 1, 1], [1, 2, 1], [2, 3, 1], [3, 0, 1], [2, 0, 1], [0, 4, 1]]
        self.g = graph(dict(atoms=[[6], [6], [6], [6], [1]], bonds=self.bonds))
        self.a = dict(atoms=[0, 1, 2], bonds=[0, 1, 4])
        self.b = dict(atoms=[0, 2, 3], bonds=[4, 2, 3])
        self.perimeter = dict(atoms=[0, 1, 2, 3], bonds=[0, 1, 2, 3])
        self.expected = {(0, 1, 2), (0, 2, 3)}

    def assess(self, rows):
        return check(rows, self.bonds, distances(self.g), self.expected)

    def test_chord(self):
        self.assertEqual(set(self.g), {0, 1, 2, 3})
        self.assertEqual(self.expected, self.assess([self.perimeter, self.a, self.b]))
        self.assertEqual(
            self.expected, self.assess([self.b, dict(atoms=[2, 1, 0], bonds=[1, 0, 4])])
        )
        self.assertEqual(normalize([2, 1, 0, 3]), (0, 1, 2, 3))

    def test_negative(self):
        for damage in [
            [self.a],
            [self.a, self.b, dict(atoms=[2, 1, 0], bonds=[1, 0, 4])],
            [self.a, self.b, dict(atoms=[1, 2, 3, 2], bonds=[1, 2, 2, 1])],
            [self.a, dict(self.b, bonds=[0, 2, 3])],
            [self.a, dict(self.b, bonds=[4, 2, -1])],
            [self.a, dict(self.b, bonds=[4, 2])],
        ]:
            with self.subTest(damage=damage), self.assertRaises(ValueError):
                self.assess(damage)
        self.expected.add((0, 1, 2, 3))
        with self.assertRaises(ValueError):
            self.assess([self.a, self.b, self.perimeter])


if __name__ == "__main__":
    unittest.main()
