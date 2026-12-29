import unittest

import numpy as np

from svd_panel import compare


class Controls(unittest.TestCase):
    def setUp(self):
        self.a = np.array([[[0., 3.], [0., 4.]]])
        self.row = np.array([[
            0, 5, .8, .6, -.6, .8, 1, 0, 0, 1,
            0, 3 / 25, 0, 4 / 25, 0, 3 / 25, 0, 4 / 25,
        ]], dtype=">f8")

    def test_identity_and_orientation(self):
        for outer in [True, False]:
            result = compare(self.a, self.row, self.row, outer)
            self.assertEqual(sum(result.values()), 1)
            for i in (0, 1, 2, 3, 6, 7):
                bad = self.row.copy()
                bad[0, i] += .1
                self.assertEqual(compare(self.a, self.row, bad, outer)["decompositionRegressions"], 1)
            # Paired signs can change with no change of the matrix.
            equivalent = self.row.copy()
            equivalent[:, [3, 5, 7, 9]] *= -1
            self.assertEqual(sum(compare(self.a, self.row, equivalent, outer).values()), 1)

    def test_solve_modes(self):
        for i, name in ((10, "raw"), (15, "cutoff")):
            bad = self.row.copy()
            bad[0, i] = -1
            result = compare(self.a, self.row, bad)
            self.assertEqual(result[name + "Regressions"], 1)
            self.assertEqual(result["decompositionRegressions"], 0)

    def test_nonfinite_or_truncated(self):
        with self.assertRaises(ValueError):
            compare(self.a, self.row, self.row[:, :-1])
        self.row[0, -1] = np.nan
        with self.assertRaises(ValueError):
            compare(self.a, self.row, self.row)


if __name__ == "__main__":
    unittest.main()
