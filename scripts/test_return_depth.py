"""Independent return-depth controls, with no sampling in routine verification."""

from itertools import combinations
import math
import unittest
from unittest.mock import patch

import return_depth as d


def synthetic(mode, name, end=4):
    # Five sites along alternating orthogonal axes with both terminal pairs anti.
    xyz = [(1, 0, 0), (0, 0, 0), (0, 0, 1.5), (-1.5, 0, 1.5), (-1.5, 0, 3)]
    path = d.two_rotors.cases[name]
    values = []
    for i in range(5):
        j = path.index(i)
        values.extend([17 if j == 4 and "Cl" in name else 6, *xyz[j]])
    values.extend(
        int(abs(path.index(i) - path.index(j)) == 1)
        for i, j in combinations(range(5), 2)
    )
    for slot in range(1, 11):
        yield f"{mode} {slot} 17 {name} " + (
            " ".join(map(str, values)) if slot <= end else "exhausted"
        )


class ReturnDepthTest(unittest.TestCase):
    def test_plan(self):
        self.assertGreater(d.plan(), .99)
        self.assertAlmostEqual(d.RADIUS, math.sqrt(2*math.log(80000)/12288))
        for seed in [0, d.SEEDS[1], d.two_rotors.seeds[0],
                     d.transitions.seeds[0], d.powered.seeds[0]]:
            with patch.object(d, "SEEDS", (seed, *d.SEEDS[1:])):
                with self.assertRaises(ValueError):
                    d.plan()
        for sign in (-1, 1):
            self.assertTrue(d.inside(sign*702))
            self.assertFalse(d.inside(sign*703))

    def test_records(self):
        name = "CCCCC"
        rows = list(synthetic(2, name))
        self.assertEqual(d.stream(iter(rows), 17, 2, name), [(0, 0)]*4 + [(9, 0)]*6)
        for bad in (
            rows[:9], rows[1:] + rows[:1], list(synthetic(2, name, 0)),
            rows[:6] + list(synthetic(2, name, 7))[6:],
            [rows[0].replace("17", "18")] + rows[1:],
            [rows[0].replace("CCCCC", "ClCCCC")] + rows[1:],
            rows[:5] + [rows[5].replace("2 6", "3 6")] + rows[6:],
            [rows[0][:-1] + "0"] + rows[1:],
            [rows[0].replace("1.5", "nan")] + rows[1:],
        ):
            with self.assertRaises(ValueError):
                d.stream(iter(bad), 17, 2, name)

    def test_different_exhaustion(self):
        rows = [
            row
            for mode in (2, 3)
            for name in d.two_rotors.cases
            for row in synthetic(mode, name, 2 if (mode, name) == (3, "ClCCCC") else 4)
        ]
        with patch.object(d, "SEEDS", (17,)), patch.object(d, "N", 1), patch.object(
            d, "plan", return_value=1.0
        ):
            result = d.inspect(iter(rows))
            self.assertEqual((result["frames"], result["exhausted"]), (30, 50))
            self.assertEqual([g["discordant"] for g in result["groups"]], [0, 0, 0, 1])
            bad = [c for c in result["comparisons"] if not c["inside"]]
            self.assertEqual([(c["slot"], c["state"], c["effect"]) for c in bad],
                             [(3, 0, 1), (3, 9, -1), (4, 0, 1), (4, 9, -1)])
            self.assertFalse(result["equivalent"])
            for changed in (rows[:-1], rows + [rows[0]]):
                with self.assertRaises(ValueError):
                    d.inspect(iter(changed))


if __name__ == "__main__":
    unittest.main()
