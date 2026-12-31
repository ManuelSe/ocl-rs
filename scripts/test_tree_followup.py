"""Negative controls for translations, planar projection and malformed paths."""

from copy import deepcopy
import unittest
from tree_followup import alter, check_geometry, move, plane


class Followup(unittest.TestCase):
    def setUp(self):
        self.example = dict(
            atoms=[
                [8, 0, 0, 0, 1, 0],
                [6, 0, 0, 0, 0, 0.35],
                [8, 0, 0, -1, -1, 0],
                [6, 0, 0, -2, -2, 0],
                [8, 0, 0, 3, -2, 0],
                [1, 0, 0, -3, -2, 0],
                [1, 0, 0, -2, -3, 0],
                [8, 0, 0, 1, -1, 0],
            ],
            bonds=[[0, 1, 2], [1, 2, 1], [1, 7, 1], [2, 3, 1], [3, 5, 1], [3, 6, 1], [4, 7, 1]],
        )

    def test_move(self):
        src = self.example
        dst = alter(src, 1, 2, -0.04)
        check_geometry(src, dst, "1-2/-0.04")
        for i in (0, 1, 4, 7):
            self.assertEqual(src["atoms"][i], dst["atoms"][i])
        dst["atoms"][3][3] += 0.01
        with self.assertRaisesRegex(ValueError, "length"):
            check_geometry(src, dst, "1-2/-0.04")

    def test_cycle(self):
        r = deepcopy(self.example)
        r["bonds"].append([0, 2, 1])
        with self.assertRaisesRegex(ValueError, "cycle"):
            move(r, 1, 2, [0, 0, 0])

    def test_angles(self):
        s = self.example
        check_geometry(s, plane(s, True), "trigonal")
        check_geometry(s, plane(s, False), "project")
        with self.assertRaisesRegex(ValueError, "projection"):
            check_geometry(s, s, "project")
        with self.assertRaisesRegex(ValueError, "angles"):
            check_geometry(s, plane(s, False), "trigonal")


if __name__ == "__main__":
    unittest.main()
