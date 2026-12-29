"""Cheap controls and checks on the explicit-pentane movement summary."""

import math
import unittest
from unittest.mock import patch

import flexible_moves as m
from common import lock, read, sha


class FlexibleMoves(unittest.TestCase):
    def test_report(self):
        record = read("reports/flexible-moves.json")
        self.assertEqual(record["pin"], lock["sha"])
        self.assertRegex(record["raw"], "^[0-9a-f]{64}$")
        for key, path in {
            "probe": m.moves.probe,
            "comparator": m.moves.__file__,
            "first": m.moves.powered.__file__,
            "transitions": m.moves.transitions.__file__,
            "twoRotors": m.moves.two_rotors.__file__,
            "common": "scripts/common.py",
            "flexibleProbe": m.PROBE,
            "contactProbe": m.CONTACT,
            "flexibleComparator": m.__file__,
        }.items():
            self.assertEqual(record[key], sha(path))
        self.assertEqual(record["controls"], m.controls())
        self.assertEqual(record["blocks"], m.N)
        self.assertEqual(record["radius"], m.RADIUS)
        self.assertEqual(record["margin"], m.MARGIN)
        self.assertEqual(record["powerAtZero"], m.plan())
        for field in ("maxDistanceError", "maxScoreError"):
            self.assertTrue(0 <= record[field] <= 1e-9)
        counts = {k: v["count"] for k, v in record["comparisons"].items()}
        self.assertEqual(record["comparisons"], m.assess(counts))
        self.assertIs(
            record["insideScreen"],
            all(v["inside"] for v in record["comparisons"].values()),
        )
        self.assertEqual(counts["lower"], record["belowMinusPi"])
        self.assertEqual(len(record["contacts"]), 6)
        for i, value in enumerate(record["contacts"]):
            points = m.torsion(m.reference(1), i // 3, (0, -1, 1)[i % 3] * math.pi / 2)
            self.assertAlmostEqual(
                value, m.score([(-x, -y, z) for x, y, z in points]), delta=1e-9
            )
            if i % 3:
                self.assertGreater(abs(value - record["contacts"][0]), 0.1)

    def test_schedule(self):
        for duplicate in (0, m.SEEDS[-1], m.moves.seeds[0]):
            with patch.object(m, "SEEDS", [duplicate] + m.SEEDS[1:]):
                self.assertRaises(ValueError, m.plan)

    def test_frequency_boundary(self):
        record = read("reports/flexible-moves.json")
        counts = {k: v["count"] for k, v in record["comparisons"].items()}
        maximum = math.ceil(m.N * (1 / 36 + m.MARGIN - m.RADIUS)) - 1
        for n in (maximum, maximum + 1):
            counts["upper"] = n
            self.assertEqual(m.assess(counts)["upper"]["inside"], n == maximum)
        counts["upper"] = counts["rotor0.quarter3"] + counts["rotor1.quarter3"] + 1
        self.assertRaises(ValueError, m.assess, counts)
        counts["upper"] = maximum
        counts["torsion"] -= 1
        counts["rotation"] += 1
        self.assertRaises(ValueError, m.assess, counts)

    def test_angle_chart(self):
        # A lower crossing may be represented by the unreduced or principal angle.
        points = m.torsion(m.reference(1), 0, -5 * math.pi / 6)
        start = -math.pi / 3
        state = [0] * 6 + [start, start]
        sample = [
            m.SEEDS[0],
            1,
            *state,
            *state,
            *(x for p in points for x in p),
            m.score(points),
        ]
        for end in (-7 * math.pi / 6, 5 * math.pi / 6):
            sample[16] = end
            labels, _, _, below = m.row(" ".join(map(str, sample)), 0)
            self.assertEqual(labels, ["torsion", "rotor0.quarter0", "lower"])
            self.assertEqual(below, end < 0)
        sample[16] = -5 * math.pi / 6
        self.assertRaises(ValueError, m.row, " ".join(map(str, sample)), 0)


if __name__ == "__main__":
    unittest.main()
