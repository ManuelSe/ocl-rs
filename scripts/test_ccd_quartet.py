"""Cartesian finite differences, symmetries and corrupt four-site packets."""

import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import struct
import ccd_quartet as q
import ccd_quartet_diff as diff


class Geometry(unittest.TestCase):
    def test_derivatives(self):
        coords = [[1.0, 0.1, 0.3], [0.2, -0.6, 0.1], [0.4, 0.8, -0.3], [1.5, 0.9, 0.6]]
        for params in [(-0.011,), (0.129,), (1.435, 4.975, -0.454), (0.0, 0.0, 3.6)]:
            key = (0, 1, 2, 3)
            e, g, _ = q.interaction(coords, key, params)
            for i in key:
                for axis in range(3):
                    x = coords[i][axis]

                    def value(h):
                        coords[i][axis] = x + h
                        return q.interaction(coords, key, params)[0]

                    for h in (1e-5, 3e-6):
                        self.assertAlmostEqual(
                            (value(h) - value(-h)) / (2 * h), g[i][axis], delta=1e-8
                        )
                    coords[i][axis] = x
            order = (2, 1, 0, 3) if len(params) == 1 else key[::-1]
            b, grad, _ = q.interaction(coords, order, params)
            self.assertAlmostEqual(b, e, delta=1e-13)
            for i, site in enumerate(order):
                for x, y in zip(grad[i], g[site], strict=True):
                    self.assertAlmostEqual(x, y, delta=1e-12)

    def test_antiperiplanar(self):
        for tilt in (0.0, 5e-6, 2e-5):
            coords = [[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, -math.cos(tilt), math.sin(tilt)]]
            e, g, near = q.interaction(coords, (0, 1, 2, 3), (1.0, 2.0, 3.0))
            self.assertEqual(near, tilt < 1e-5)
            self.assertAlmostEqual(
                q.dot(g[3], (0, math.sin(tilt), math.cos(tilt))),
                (math.sin(tilt) + 4 * math.sin(2 * tilt) + 9 * math.sin(3 * tilt)) / 2,
                delta=1e-13,
            )
            self.assertGreaterEqual(e, -1e-14)
        coords[0] = [0.5, 0, 0]
        with self.assertRaisesRegex(ValueError, "singular"):
            q.interaction(coords, (0, 1, 2, 3), (1.0, 2.0, 3.0))

    def test_difference_gate(self):
        row = dict(id="X", atoms=[[6, 0, 0, 0.0, 0.0, 0.0]] * 4)
        data = bytearray()
        for rev in range(2):
            data.extend(
                struct.pack(">HcBi4iiiB28d", 1, b"X", rev, 4, 1, 1, 1, 1, 0, 0, 1, *([0.0] * 28))
            )
        with TemporaryDirectory() as tmp, patch.object(diff, "rows", return_value=[row]):
            left, right = Path(tmp) / "x", Path(tmp) / "y"
            left.write_bytes(data)
            for pos, ok in [(41, True), (33, False), (49, False), (145, False), (16, False)]:
                other = data.copy()
                struct.pack_into(">d", other, pos, 1.0)
                right.write_bytes(other)

                def run():
                    return diff.compare(left, left, right, ["torsionHeavy"])

                if ok:
                    self.assertEqual(run()["counts"], {"torsionHeavy": 1})
                else:
                    with self.assertRaises(ValueError):
                        run()
            right.write_bytes(data[:-1])
            with self.assertRaises(ValueError):
                run()


if __name__ == "__main__":
    unittest.main()
