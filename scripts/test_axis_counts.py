"""Challenge both directions of the axis correspondence check."""

import sys
import unittest
from pathlib import Path
from axis_counts import check, identity, source


class AxisControls(unittest.TestCase):
    def test_missing_and_duplicate(self):
        with self.assertRaisesRegex(ValueError, "missing"):
            check(self.lines[:-1])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            check(self.lines[:1] * 2)
        fields = self.lines[0].split("\t")
        fields[7] = fields[7].replace("0:-1:0:0", "0:-1:0:1", 1)
        with self.assertRaisesRegex(ValueError, "drawing"):
            check(["\t".join(fields)])

    def test_partition(self):
        unchanged = lambda n, t, split, mask: identity(source(n, 0, t, split, 0, 0, mask), 0)
        for n in range(2, 6):
            full = range(1 << n)
            self.assertEqual(len({unchanged(n, 0, 0, m) for m in full}), n + 1)
            self.assertEqual(len({unchanged(n, 1, 0, m) for m in full}), n // 2 + 1)
            self.assertEqual(len({unchanged(n, 1, -1, m) for m in full}), 1)
        self.assertNotEqual(unchanged(4, 1, 2, 3), unchanged(4, 1, 2, 5))
        self.assertEqual(unchanged(4, 1, 2, 5), unchanged(4, 1, 2, 6))

    def test_collision(self):
        lines = self.lines.copy()
        first = lines[0].split("\t")
        other = next(s.split("\t") for s in lines if s.startswith("2\t0\t0\t0\t0\t0\t1\t"))
        first[8] = other[8]
        first[11] = other[11]
        lines[0] = "\t".join(first)
        issues = check(lines)["issues"]["identical-absolute"]
        for key in ("collision", "split", "permutation", "copyId", "decodeId", "decodeClass"):
            self.assertEqual(issues[key], 1)


if __name__ == "__main__":
    AxisControls.lines = Path(sys.argv.pop()).read_text().splitlines()
    unittest.main()
