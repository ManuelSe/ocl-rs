"""Cross-check analytic torsions, reflected coordinates and off-peak controls."""

import unittest

from inverse_crosscheck import PEAKS, state
from test_inverse_paths import fixture


class Dihedrals(unittest.TestCase):
    def test_geometry(self):
        for h, group in enumerate(PEAKS):
            for j in range(4):
                index = 4 * h + j

                def read(degrees, flip=False):
                    return state(fixture(index, degrees, flip=flip).split(), group, j % 2, j >= 2)

                with self.subTest(group=group, index=index):
                    for label, peak in zip("ABCD", PEAKS[group]):
                        self.assertEqual(read(peak), label)
                    self.assertEqual(read(None), "-")
                    with self.assertRaisesRegex(ValueError, "hand"):
                        read(PEAKS[group][0], True)
                    with self.assertRaisesRegex(ValueError, "off peak"):
                        read(PEAKS[group][0] + 1)


if __name__ == "__main__":
    unittest.main()
