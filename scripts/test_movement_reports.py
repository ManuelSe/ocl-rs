"""Cheap consistency checks on two development reports. Raw capture is separate."""

from collections import Counter
import math
import unittest
from unittest.mock import patch

import moves
import two_rotors
from common import lock, read, sha


class MovementReports(unittest.TestCase):
    def check_inputs(self, module, path):
        report = read(path)
        self.assertEqual(report["pin"], lock["sha"])
        self.assertEqual(report["probe"], sha(module.probe))
        self.assertEqual(report["comparator"], sha(module.__file__))
        self.assertEqual(report["common"], sha("scripts/common.py"))
        self.assertEqual(report["first"], sha("scripts/powered.py"))
        self.assertEqual(report["transitions"], sha("scripts/transitions.py"))
        self.assertRegex(report["raw"], "^[0-9a-f]{64}$")
        self.assertEqual(report["blocks"], module.N)
        self.assertEqual(report["radius"], module.RADIUS)
        self.assertEqual(report["margin"], module.MARGIN)
        self.assertEqual(report["controls"], module.controls())
        self.assertEqual(report["powerAtZero"], module.plan())
        return report

    def test_rigid_and_torsion_moves(self):
        m = moves
        r = self.check_inputs(m, "reports/moves.json")
        self.assertEqual(r["twoRotors"], sha(two_rotors.__file__))
        self.assertTrue(0 <= r["maxDistanceError"] <= 1e-9)
        self.assertTrue(0 <= r["maxScoreError"] <= 1e-9)
        counts = Counter({key: v["count"] for key, v in r["comparisons"].items()})
        self.assertEqual(r["comparisons"], m.assess(counts))
        self.assertEqual(
            sum(counts[k] for k in ("rotation", "translation", "idle")), m.N
        )
        for move in ("rotation", "translation"):
            for group in ("octant", "shell"):
                self.assertEqual(
                    sum(
                        n for k, n in counts.items() if k.startswith(move + "." + group)
                    ),
                    counts[move],
                )
        self.assertEqual(
            sum(n for k, n in counts.items() if k.startswith("torsion")), m.N
        )
        self.assertIs(
            r["equivalent"], all(v["inside"] for v in r["comparisons"].values())
        )

    def test_two_rotor_frequencies(self):
        t = two_rotors
        r = self.check_inputs(t, "reports/two-rotors.json")
        self.assertEqual(r["frames"], 12 * t.N)
        self.assertEqual(len(r["comparisons"]), 54)
        self.assertTrue(0 <= r["boundaryTies"] <= 2 * r["frames"])
        self.assertEqual(len(r["discordant"]), 2)
        self.assertTrue(all(0 <= x <= t.N for x in r["discordant"]))
        index = 0
        for i in (0, 2):
            for slot in (1, 2, 3):
                totals = [0, 0]
                for state in range(9):
                    item = r["comparisons"][index]
                    index += 1
                    self.assertEqual(item["names"], list(t.cases)[i : i + 2])
                    self.assertEqual((item["slot"], item["state"]), (slot, state))
                    a, b = item["counts"]
                    for j, n in enumerate((a, b)):
                        self.assertIs(type(n), int)
                        self.assertTrue(0 <= n <= t.N)
                        totals[j] += n
                    self.assertLessEqual(abs(a - b), r["discordant"][i // 2])
                    self.assertEqual(item["effect"], (a - b) / t.N)
                    self.assertIs(
                        item["inside"], abs(item["effect"]) + t.RADIUS < t.MARGIN
                    )
                self.assertEqual(totals, [t.N, t.N])
        self.assertIs(r["equivalent"], all(v["inside"] for v in r["comparisons"]))

    def test_bad_frequency(self):
        for value in [-1, moves.N + 1, True, 1.0, math.nan, math.inf]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                moves.assess(Counter(accept=value))
        with self.assertRaises(ValueError):
            moves.assess(Counter(extra=1))
        with patch.object(moves, "seeds", [two_rotors.seeds[0]] + moves.seeds[1:]):
            with self.assertRaises(ValueError):
                moves.plan()


if __name__ == "__main__":
    unittest.main()
