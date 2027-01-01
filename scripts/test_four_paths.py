"""Controls for a descriptive comparison of paired paths."""

import unittest
from unittest.mock import patch

import numpy as np
import four_paths as f


class Paths(unittest.TestCase):
    def setUp(self):
        size = patch.object(f.plan, "N", 2)
        size.start()
        self.addCleanup(size.stop)
        self.a = np.zeros((2, 2, 3, 82, 2), dtype=np.uint8)
        self.a[..., 3:, 0] = 81

    def test_exchange(self):
        self.a[0, 0, 0, :3, 0] = [2, 3, 0]
        self.a[0, 0, 1, :3, 0] = [2, 0, 3]
        x = f.describe(self.a)["2"]["comparisons"][0]
        self.assertEqual(x["sameFirstSector"], 2)
        self.assertEqual(x["sameSequence"], 1)
        self.assertEqual(x["identicalPrefix"][1], 1)
        self.assertEqual(x["identicalPrefix"][82], 1)
        self.assertEqual(x["sameLength"], 2)

    def test_mask_and_length(self):
        self.a[0, 1, 1, 0, 1] = 14
        self.a[1, 1, 1, 2, 0] = 81
        x = f.describe(self.a)["4"]["comparisons"][0]
        self.assertEqual(x["sameFirstSector"], 2)
        self.assertEqual(x["sameFirstFoldMask"], 1)
        self.assertEqual(x["sameLength"], 1)
        self.assertEqual(x["maxLengthGap"], 1)
        self.assertEqual(x["identicalPrefix"][:3], [1, 0, 1])

    def test_invalid(self):
        for slot, pair in [
            (1, [82, 0]),
            (2, [1, 1]),
            (3, [81, 8]),
            (0, [81, 0]),
            (80, [5, 0]),
            (81, [1, 0]),
        ]:
            with self.subTest(slot=slot, pair=pair), self.assertRaises(ValueError):
                damaged = self.a.copy()
                damaged[0, 1, 0, slot] = pair
                f.describe(damaged)


if __name__ == "__main__":
    unittest.main()
