"""Adversarial observations for the MMFF pair comparison."""

from decimal import localcontext
from itertools import product
import unittest
from vdw_grid import pair, parameters, compare, STEPS


class Grid(unittest.TestCase):
    def setUp(self):
        ctx = localcontext()
        ctx.__enter__().prec = 64
        self.addCleanup(ctx.__exit__, None, None, None)
        all_rows = parameters()
        self.rows = {i: all_rows[i] for i in [31, 70]}
        self.lines = []
        for i, j in product(self.rows, repeat=2):
            # Independent isolated water numbers from the previous panel.
            r, e = {
                (31, 31): (2.613798504611609, 0.021574173607307295),
                (70, 70): (3.7568980897709384, 0.07625459795691678),
            }.get((i, j), (2.548278637753019, 0.018297863420582958))
            self.lines.append(f"{i} {j} {self.rows[i][3]} {self.rows[j][3]} {r} {e}")
            for k in STEPS:
                x = k * 0.875 / r
                u = e * (1.07 / (x + 0.07)) ** 7
                v = 1.12 / (x**7 + 0.12)
                slope = (-7 * u / r) * ((v - 2) / (x + 0.07) + v * x**6 / (x**7 + 0.12))
                grad = [
                    s + slope * d / 7
                    for s, d in zip((1, -2, 3, -4, 5, -6), (-2, 3, -6, 2, -3, 6), strict=True)
                ]
                self.lines.append(" ".join(map(str, (k, u * (v - 2), *grad))))

    def test_reference(self):
        self.assertEqual(compare(iter(self.lines), self.rows)["components"], 168)

    def test_damage(self):
        for index, field, value in [
            (0, 1, "70"),
            (0, 2, "A"),
            (0, 4, "0"),
            (8, 5, "0"),
            (1, 0, "2"),
            (1, 1, "0"),
            (2, 2, "0"),
            (2, 7, "Infinity"),
        ]:
            with self.subTest(index=index, field=field):
                copy = self.lines.copy()
                row = copy[index].split()
                row[field] = value
                copy[index] = " ".join(row)
                with self.assertRaises(ValueError):
                    compare(iter(copy), self.rows)

    def test_shape(self):
        for bad in (self.lines[:-1], self.lines + ["tail"], self.lines[::-1]):
            with self.assertRaises(ValueError):
                compare(iter(bad), self.rows)

    def test_scaling(self):
        params = parameters()
        d, a = params[31], params[70]
        r, e = pair(a, d)
        self.assertEqual(pair(d, a), (r, e))
        self.assertEqual(r, (d[0] + a[0]) * 2 / 5)
        simple, depth = pair(d, (*a[:3], "-"))
        self.assertEqual(e, depth / 2)
        self.assertGreater(pair((*d[:3], "-"), a)[0], simple)


if __name__ == "__main__":
    unittest.main()
