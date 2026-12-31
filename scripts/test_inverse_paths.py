"""Analytic rotations and damaged controls for one-sided lookup sequences."""

from collections import Counter
from itertools import combinations
import math
import unittest
import natural_inverse_capture as design
import inverse_paths as check


def fixture(idx, angle, slot=1, flip=False):
    label = f"2 {slot} 17 {design.CASES[idx]}"
    if angle is None:
        return label + " exhausted"
    sign = -1 if (idx % 4 > 1) != flip else 1
    x, z = [(8, 9), (53, 8), (16, 8)][idx // 4]
    rad = math.radians(angle)
    sites = [
        (6, 0, 1, 0),
        (6, 0, 0, 0),
        (z, 0, 0, sign),
        (6, 1, 0, 0),
        (x, 1, math.sin(rad), sign * math.cos(rad)),
    ]
    order = (2, 1, 0, 3, 4) if idx % 2 else (4, 3, 1, 0, 2)
    edges = {(0, 1), (1, 2), (1, 3), (3, 4)}
    return " ".join(
        [
            label,
            *(str(c) for i in order for c in sites[i]),
            *(str(int(tuple(sorted(p)) in edges)) for p in combinations(order, 2)),
        ]
    )


class Inverse(unittest.TestCase):
    def test_mapped(self):
        for idx in range(12):
            for i, angle in enumerate(check.PEAKS[idx // 4]):
                state, v, (observed, dist, tie) = check.frame(fixture(idx, angle), 17, idx, 2, 1)
                self.assertEqual((state, v, observed, tie), ("ABCD"[i], 1, angle, False))
                self.assertLess(dist, 1e-10)
            with self.assertRaisesRegex(ValueError, "configuration"):
                check.frame(fixture(idx, 10, flip=True), 17, idx, 2, 1)

    def test_damage(self):
        for index, value in [
            (0, "4"),
            (1, "2"),
            (2, "19"),
            (3, "CO"),
            (4, "7"),
            (5, "nan"),
            (24, "0"),
            (25, "1"),
        ]:
            f = fixture(0, 289).split()
            f[index] = value
            with self.subTest(index=index), self.assertRaises(ValueError):
                check.frame(" ".join(f), 17, 0, 2, 1)

    def test_ties(self):
        self.assertEqual(check.nearest(291, check.PEAKS[2]), ("C", 9.0, True))
        self.assertEqual(check.nearest(1, [359, 90]), ("A", 2.0, False))
        self.assertEqual(check.nearest(-60, check.PEAKS[2]), ("D", 0.0, False))

    def test_exhaustion(self):
        def observe(seq):
            lines = (fixture(8, x, k + 1) for k, x in enumerate(seq))
            return check.path(lines, 17, 8, 2, dict(angle=Counter(), ties=0, maximum=0.0))

        self.assertEqual(observe([300, 62, None, None]), ("DA--", 1))
        for seq in ([None] * 4, [62, None, 182, None], [62, None]):
            with self.assertRaises(ValueError):
                observe(seq)

    def test_joint(self):
        n = design.N // 2
        counts = {
            (idx, s): Counter({"ABCD": n, "BADC": n}) for idx in range(12) for s in check.STRATEGIES
        }
        normal = check.compare(counts, 1.0)
        self.assertEqual(len(normal["comparisons"]), 15480)
        self.assertEqual(normal["failed"], [])
        # Same slot counts, different order within a seed.
        counts[8, 2] = Counter({"ABDC": n, "BACD": n})
        failed = check.compare(counts, 1.0)["failed"]
        self.assertEqual(len(failed), 8)
        self.assertTrue(all("path:" in k for k in failed))
        with self.assertRaises(ValueError):
            check.margins(Counter({"A-A-": 2 * n}))


if __name__ == "__main__":
    unittest.main()
