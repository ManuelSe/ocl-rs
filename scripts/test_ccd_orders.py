"""Deliberately damage the input and the observed tree reconstructions."""

from itertools import product
import unittest

from ccd_orders import classify, grid_changes, prepare, solve


def hydrogen_cyanide():
    return dict(
        id="control",
        atoms=[[6, 0, 0, 0, 0, 0], [7, 0, 0, 1.16, 0, 0], [1, 0, 0, -1.07, 0, 0]],
        bonds=[[0, 1, 3], [0, 2, 1]],
    )


class TreeChecks(unittest.TestCase):
    def test_valence(self):
        self.assertEqual({(0, 1): 3, (0, 2): 1}, solve([6, 7, 1], [(0, 2), (0, 1)]))
        self.assertEqual(
            {(0, 1): 2, (0, 2): 1, (0, 3): 1}, solve([6, 8, 1, 1], [(0, 1), (0, 2), (0, 3)])
        )
        with self.assertRaises(ValueError):
            solve([6, 6, 6], [(0, 1), (0, 2), (1, 2)])
        with self.assertRaises(ValueError):
            solve([1, 1], [(0, 1), (0, 1)])
        with self.assertRaises(ValueError):
            solve([6, 6], [(0, 1)])
        row = hydrogen_cyanide()
        row["bonds"][0][2] = 2
        with self.assertRaisesRegex(ValueError, "multiplicity"):
            prepare(row)

    def test_results(self):
        row = hydrogen_cyanide()
        self.assertEqual({"exact"}, classify(row, 2, ["0-1=3", "0-2=1"]))
        self.assertEqual({"exact"}, classify(row, 0, ["0-1=3"]))
        self.assertEqual({"order", "deficit"}, classify(row, 2, ["0-1=2", "0-2=1"]))
        self.assertEqual({"order", "excess"}, classify(row, 2, ["0-1=3", "0-2=2"]))
        self.assertEqual({"connectivity", "deficit"}, classify(row, 2, ["0-1=3"]))
        self.assertEqual({"charge", "excess", "netCharge"}, classify(row, 0, ["0-1=3", "1=-1"]))
        for bad in (["0-1=3", "0-1=3"], ["1-0=3"], ["0-2=1"], ["0-1=4"], ["missing"]):
            with self.assertRaises(ValueError):
                classify(row, 0, bad)

    def test_missing_hydrogen(self):
        row = hydrogen_cyanide()
        row["atoms"][2][3] = None
        self.assertEqual({"missing"}, classify(row, 2, ["missing"]))
        with self.assertRaises(ValueError):
            classify(row, 2, ["0-1=3", "0-2=1"])
        self.assertEqual({"exact"}, classify(row, 0, ["0-1=3"]))

    def test_grid(self):
        grid = [
            f"{z} {a} {r} 1 2 1"
            for z, a, r in product(
                (9, 17, 35, 53),
                (110, 120, 152, 155, 160, 165, 170, 175, 180),
                (1.2, 1.34, 1.45, 1.55),
            )
        ]
        self.assertFalse(grid_changes(grid, grid))
        for bad in (grid[1:], grid[::-1], grid + grid[:1], [grid[0][:-1] + "2", *grid[1:]]):
            with self.assertRaises(ValueError):
                grid_changes(grid, bad)


if __name__ == "__main__":
    unittest.main()
