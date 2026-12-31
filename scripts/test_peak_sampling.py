from unittest import TestCase, main
import numpy as np

from peak_sampling import aligned, read


class Sampling(TestCase):
    def test_proper_rotations(self):
        xyz = np.array([[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]])
        turned = xyz[:, :, [1, 2, 0]] + [5, -3, 11]
        self.assertLess(aligned(xyz, turned)[0], 1.0e-13)
        self.assertGreater(aligned(xyz, turned[:, :, [0, 2, 1]])[0], 0.4)

    def test_schedule(self):
        key = "C[C@](C(O)=O)(N)O"
        for row in ("", key + " 1 2", key + " 1 1 " + "0x0p0 " * 215, key + " 1 1 " + "nan " * 215):
            with self.assertRaises(ValueError):
                read(iter([row]))


if __name__ == "__main__":
    main()
