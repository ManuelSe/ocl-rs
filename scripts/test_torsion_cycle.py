"""Synthetic controls for cyclic intervals, peak weights and lookup orientation."""

from unittest import TestCase, main
from torsion_cycle import audit, palette, parse, predict


class Periodic(TestCase):
    def test_weighted(self):
        data = [(9, 54, 1, 22), (356, 45, 339, 361)]
        self.assertEqual(tuple(data), predict(data, 360, 12))
        self.assertEqual(((3, 99, -21, 22),), predict(data, 360, 13))
        self.assertEqual(
            ((0, 2, -10, 10), (180, 2, 170, 190)),
            predict([(4, 1, 1, 10), (176, 1, 170, 181)], 180, 8),
        )

    def test_rounding(self):
        self.assertEqual(((358, 2, 352, 364),), predict([(2, 1, 0, 4), (353, 1, 352, 355)], 360, 9))
        self.assertEqual(((3, 2, -3, 12),), predict([(0, 1, -3, 1), (5, 1, 3, 12)], 360, 10))

    def test_priority(self):
        peaks = ((-2, 45, -4, 12), (18, 55, 14, 23))
        color = palette(peaks, ">", False)
        self.assertEqual("32222211", color[170:178])
        self.assertEqual("121", color[192:195])
        self.assertEqual(color[176], palette(peaks, "<", True)[184])
        self.assertEqual("3", palette(peaks, "<", True)[210])

    def test_lookup(self):
        peaks = ((60, 100, 50, 70),)
        forward = palette(peaks, ">", False)
        opposite = palette(peaks, "<", True)
        keys = ["a>", "a<", "b<"]
        table = {k: (peaks, c) for k, c in zip(keys, (forward, opposite, forward), strict=True)}
        self.assertNotEqual(opposite, forward)
        report = audit(keys, table, table, {})
        self.assertFalse(any(k.endswith("Mismatch") and v for k, v in report.items()))
        bad = dict(table)
        bad["b<"] = (peaks, "0" * 360)
        bad["a<"] = (peaks, forward)
        report = audit(keys, bad, table, {})
        self.assertEqual(1, report["missing"])
        self.assertEqual(360, report["singleDegrees"])
        self.assertEqual(1, report["pairedMismatch"])

    def test_capture(self):
        s = "1\t0,100,-5,5\t" + "1" * 360
        parse([s], ["a"])
        for lines in ([], [s, s], [s[1:]], [s[:-1]], [s[:-1] + "4"], [s.replace("100", "-1")]):
            with self.assertRaises(ValueError):
                parse(lines, ["a"])


if __name__ == "__main__":
    main()
