"""Angle checks from the water table rows and independent Cartesian differences."""

import math
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import ccd_angles as ca


class Angles(unittest.TestCase):
    def test_rotations(self):
        xyz = [[1.0, 0.2, 0.3], [0.2, -0.6, 0.1], [0.4, 0.8, -0.3]]
        for params in [(False, 0.658, 103.978), (True, 0.463, 180.0), (118.0, 1.1, 1.2, 0.3, -0.2)]:
            energy, g = ca.contribution(xyz, (0, 1, 2), params)
            for i in range(3):
                for d in range(3):
                    x = xyz[i][d]

                    def value(h):
                        xyz[i][d] = x + h
                        return ca.contribution(xyz, (0, 1, 2), params)[0]

                    for h in (1.0e-5, 3.0e-6):
                        self.assertAlmostEqual(
                            (value(h) - value(-h)) / (2 * h), g[i][d], delta=3.0e-8
                        )
                    xyz[i][d] = x
        rev, back = ca.contribution(xyz, (2, 1, 0), (118.0, 1.2, 1.1, -0.2, 0.3))
        self.assertEqual(rev, energy)
        self.assertEqual(back, g[::-1])

    def test_straight(self):
        xyz = [[-1.0, 0, 0], [0.0, 0, 0], [1.0, 0, 0]]
        self.assertEqual(
            ca.contribution(xyz, (0, 1, 2), (True, 0.463, 180.0)), (0.0, ([0.0] * 3,) * 3)
        )
        with self.assertRaisesRegex(ValueError, "singular"):
            ca.contribution(xyz, (0, 1, 2), (False, 0.658, 103.978))

    def test_water(self):
        row = dict(
            id="W",
            atoms=[[1, 0, 0, 1.0, 0.0, 0.0], [8, 0, 0, 0.0, 0.0, 0.0], [1, 0, 0, 0.0, 1.0, 0.0]],
            bonds=[[0, 1, 1], [1, 2, 1]],
        )
        x = math.radians(90 - 103.978)
        b = -0.006981317 * (90 - 103.978)
        data = bytearray()
        for rev in (0, 1):
            data.extend(struct.pack(">HcBi3i", 1, b"W", rev, 3, 31, 70, 31))
            data.extend(struct.pack(">4iBdd", 1, 2, 1, 0, 0, 0.658, 103.978))
            data.extend(struct.pack(">4i5dB", 1, 0, 1, 2, 103.978, 0.969, 0.969, 0.210, 0.210, 1))
            for e, radial, slope in [
                (0.5 * 143.9325 * 0.658 * x * x * (1 + b), 0, 143.9325 * 0.658 * x * (1 + 1.5 * b)),
                (143.9325 * 0.210 * 0.062 * x, 143.9325 * 0.210 * x, 143.9325 * 0.210 * 0.062),
            ]:
                data.extend(
                    struct.pack(
                        ">11d",
                        e,
                        0,
                        radial,
                        -slope,
                        0,
                        slope - radial,
                        slope - radial,
                        0,
                        -slope,
                        radial,
                        0,
                    )
                )
        with TemporaryDirectory() as tmp, patch.object(ca, "rows", return_value=[row]):
            f = Path(tmp) / "obs"
            f.write_bytes(data)
            self.assertEqual(ca.analyze(f, f)["counts"]["components"], 36)
            for pos, fmt in [
                (8, "i"),
                (20, "i"),
                (24, "i"),
                (36, "B"),
                (37, "d"),
                (45, "d"),
                (69, "d"),
                (77, "d"),
                (93, "d"),
                (109, "B"),
                (110, "d"),
                (118, "d"),
                (126, "d"),
                (198, "d"),
                (214, "d"),
            ]:
                damaged = data.copy()
                struct.pack_into(">" + fmt, damaged, pos, 5)
                f.write_bytes(damaged)
                with self.subTest(pos=pos), self.assertRaises(ValueError):
                    ca.analyze(f, f)


if __name__ == "__main__":
    unittest.main()
