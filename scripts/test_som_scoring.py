"""Deliberately damaged test summaries and exact one-cell controls."""

import unittest
from fractions import Fraction
from som_scoring import audit, winner


class Scoring(unittest.TestCase):
    def setUp(self):
        self.rows = [
            "total=10800 quick=10800 npe=0 exact=10800 overrun=0",
            "saved=108 queries=216 npe=0 overrun=0 nonfinite=0 unchanged=0",
        ]
        ref = Fraction(11)
        for i in range(16):
            ref += Fraction(16 - i, 32) * ((1 if i % 2 else -1) - ref)
        self.assertEqual(ref, winner())
        for k in range(3):
            for topology in (0, 8):
                for fast in (0, 32):
                    self.rows.append(f"{k|topology|fast} 0.03125 {float(ref)}")

    def observe(self):
        return audit(("\n".join(self.rows) + "\n").encode("ascii"))

    def test_wrong_update(self):
        self.assertEqual(self.observe()["failedModes"], [])
        self.rows[2] = "0 0.03125 5"
        self.assertEqual(self.observe()["failedModes"], [0])

    def test_counts(self):
        self.rows[0] = self.rows[0].replace("quick=10800", "quick=10799")
        with self.assertRaises(ValueError):
            self.observe()

    def test_duplicate(self):
        self.rows[-1] = self.rows[2]
        with self.assertRaises(ValueError):
            self.observe()

    def test_nonfinite(self):
        self.rows[2] = "0 NaN 11"
        with self.assertRaises(ValueError):
            self.observe()
        self.rows[1] = self.rows[1].replace("nonfinite=0", "nonfinite=1")
        self.assertEqual(self.observe()["failedModes"], [0])


if __name__ == "__main__":
    unittest.main()
