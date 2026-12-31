import unittest
from line_sweep import count


class SweepTest(unittest.TestCase):
    plan = [(1, 0, 1, 32)]
    row = "1 0 1 32 0.015625 0 1 true 0.015625 0 0.015625 1"

    def test_exact(self):
        result = count([self.row], [self.row], self.plan)
        self.assertEqual(result["converged"], 1)
        self.assertEqual(result["lostBest"], 0)

    def test_lost_point(self):
        worse = self.row.replace("true 0.015625 0 0.015625", "false 0 0 0")
        results = count([self.row], [worse], self.plan)
        self.assertEqual(results["lostBest"], 1)
        self.assertEqual(results["worse"], 1)
        self.assertEqual(results["changedElsewhere"], 1)

    def test_damaged(self):
        for field, value in [
            (3, "31"),
            (4, "0.02"),
            (5, "NaN"),
            (6, "0"),
            (6, "1.5"),
            (7, "1"),
            (9, "0.2"),
            (10, "Infinity"),
        ]:
            a = self.row.split()
            a[field] = value
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                count([self.row], [" ".join(a)], self.plan)

    def test_missing(self):
        with self.assertRaises(ValueError):
            count([], [], self.plan)
        with self.assertRaises(ValueError):
            count([self.row], [self.row, self.row], self.plan)


if __name__ == "__main__":
    unittest.main()
