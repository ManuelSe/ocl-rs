"""Adversarial checks of fixed masks, endpoint energies and failed minimizations."""

import io
import math
import struct
import unittest

import ccd_relax as relax


class Spring:
    def CalcEnergy(self, x):
        return sum(v * v / 2 for v in x)

    def CalcGrad(self, x):
        return x


class Checks(unittest.TestCase):
    def test_curvature(self):
        from relax_paths import curvature

        class Saddle:
            def CalcEnergy(self, p):
                self.last = p.copy()
                x, y, z = p
                return -x * x + 2 * y * y + z * z

            def CalcGrad(self, p):
                if p != self.last:
                    raise ValueError("stale cache")
                x, y, z = p
                return [-2 * x, 4 * y, 2 * z]

        points = []
        full = curvature(Saddle(), [0.0, 0.0, 0.0], [0, 1, 2], points)
        restricted = curvature(Saddle(), [0.0, 0.0, 0.0], [1, 2], None)
        self.assertEqual(len(points), 3)
        self.assertEqual([v for p, v in points], [0.0, -1e-4, -1e-4])
        for fit in full["estimates"]:
            self.assertAlmostEqual(fit["minimum"], -2.0)
            self.assertEqual(fit["negative"], 1)
        for fit in restricted["estimates"]:
            self.assertAlmostEqual(fit["minimum"], 2.0)
            self.assertEqual(fit["negative"], 0)

        class Skew(Saddle):
            def CalcGrad(self, p):
                return [p[1], 0, 0]

        with self.assertRaisesRegex(ValueError, "asymmetric"):
            curvature(Skew(), [0.0, 0.0, 0.0], [0, 1, 2], None)

    def test_projection(self):
        a = [3, 4, 0]
        e, g, d = relax.endpoint(Spring(), a, a, [False, True, False])
        self.assertEqual((e, g), (12.5, 4))
        self.assertAlmostEqual(d, 4e-5 - 0.5e-10, places=13)
        self.assertEqual(relax.endpoint(Spring(), a, a, [False] * 3), (12.5, 0, 0))
        for b in [[3.001, 4, 0], [3, math.nan, 0], [3, 4]]:
            with self.assertRaises(ValueError):
                relax.endpoint(Spring(), a, b, [False, True, True])
        with self.assertRaisesRegex(ValueError, "cutoff"):
            relax.endpoint(Spring(), [0] * 6, [0, 0, 0, 100, 0, 0], [True] * 6)

    def test_status(self):
        s = relax.Scores()
        s.check("X", "free", 1, 0, 1, 0, (0, 1, 1))
        self.assertEqual([x[2] for x in s.failures], ["status", "increase", "final"])
        self.assertFalse(s.descents)
        s.check("Y", "heavy", 0, 1, 0, 1.01, (0, 1, 1))
        self.assertEqual(s.descents, {"Y/heavy": 1})
        self.assertEqual(s.report()["failures"], 4)
        self.assertEqual(s.report()["individual"], s.failures)
        with self.assertRaises(ValueError):
            s.check("X", "fixed", 0, 1, 0, 1, (0, 0, 0))
        with self.assertRaises(ValueError):
            s.check("X", "free", 3, 0, 0, 0, (0, 0, 0))

    def test_stream(self):
        parts = []
        for rev in (0, 1):
            parts.append(struct.pack(">HcBi2iB", 1, b"X", rev, 2, 1, 5, 1))
            for fixed in (0, 1, 2):
                parts.append(struct.pack(">idid6d", fixed, 0, 0, 0, *([0] * 6)))

        def read(data):
            s = relax.Scores()
            relax.observe(
                io.BytesIO(data), dict(id="X", atoms=[[6], [1]]), (1, 5), [0] * 6, Spring(), 0, s
            )
            return s

        raw = b"".join(parts)
        self.assertFalse(read(raw).failures)
        for i in range(len(raw)):
            with self.assertRaises((ValueError, struct.error)):
                read(raw[:i])
        for i in (2, 3, 7, 11, 15, 16, 20):
            corrupt = bytearray(raw)
            corrupt[i] ^= 1
            with self.assertRaises(ValueError):
                read(corrupt)


if __name__ == "__main__":
    unittest.main()
