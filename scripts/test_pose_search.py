"""Controls for rotation composition and engine acceptance."""

import math
import unittest

from pose_acceptance import check, expected
from pose_composition import Draws, spin_error


class PoseSearch(unittest.TestCase):
    def test_stream(self):
        rng = Draws(12345)
        self.assertEqual(rng.uniform(), 0.3618031071604718)
        self.assertEqual(rng.uniform(), 0.932993485288541)

    def test_order(self):
        half = math.pi / 2
        x, y = [half, 0, 0], [0, half, 0]
        u = 2 * math.pi / (3 * math.sqrt(3))
        self.assertLess(spin_error(x, y, [u, u, -u]), 1e-12)
        self.assertGreater(spin_error(x, y, [u, u, u]), 1)
        self.assertGreater(spin_error(x, y, y), 1)

    def test_trace(self):
        # First uphill rejected, downhill accepted, then equal energy
        # accepted. Best remains at position two.
        case = (12345, (100, 104, 99, 99))
        trace = "12345 F0 F0 F0 P0 F1 S0 P0 F2 F2 F2 F2 P2 F3 F3 F3 F3 S2 C2 R2 1002.0 0.8330913489710237"
        self.assertEqual(check([case], [trace])["restoredEarlierBest"], 1)
        for before, after in [("S0 ", ""), ("P0 F2", "P1 F2"), ("F1", "F1 F1 F1 F1"),
                              ("S2", "S3"), ("C2 R2", "R2 C2"), ("1002.0", "99.0"),
                              ("0.8330913489710237", "0.932993485288541")]:
            with self.assertRaises(ValueError):
                check([case], [trace.replace(before, after)])
        with self.assertRaises(ValueError):
            check([case], [])

    def test_cutoff(self):
        events, draw, counts = expected(12345, (101, 100, 99.999))
        self.assertEqual(events.count("F1"), 1)
        self.assertEqual(events.count("F2"), 4)
        self.assertEqual(draw, 0.3618031071604718)
        self.assertEqual(counts["downhill"], 2)


if __name__ == "__main__":
    unittest.main()
