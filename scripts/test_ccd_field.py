"""Controls on force aggregation, scale and the whole-field record reader."""

import io
import math
import struct
import unittest

import ccd_field as cf


class Field(unittest.TestCase):
    def test_factor(self):
        for x, expected in [
            (99, 0.1),
            (101, 0.1 * 0.1),
            (999, 0.1 * 0.1),
            (1001, 0.1 * 0.05),
            (2001, 0.1 * 0.025),
        ]:
            self.assertEqual(cf.factor([(0, 1), (0, 1), (-10 * x, 1), (x, 1)]), expected)
        for x in (100.0, 1000.0, 2000.0):
            with self.assertRaisesRegex(ValueError, "threshold"):
                cf.factor([(0, 1), (0, 1), (x, 1)])

    def test_cancellation(self):
        self.assertEqual(cf.combine([[(x, 1)] for x in (1e20, 1.0, -1e20, 0, 0, 0, 0)]), [(1.0, 7)])
        with self.assertRaises(ValueError):
            cf.combine([[(1.0, 1)]] * 6)
        with self.assertRaises(ValueError):
            cf.combine([[(1.0, 1)]] * 6 + [[]])

    def test_packet(self):
        row = dict(id="X", atoms=[[6], [6]])
        terms = [(x, 1.0) for x in (2.0, 2.0, 200.0, 0, 0, -200.0, 0, 0)]
        ref = ((1, 1), [terms, terms], None)
        data = bytearray()
        for mode in (0, 1):
            data.extend(struct.pack(">HcBi2iB", 1, b"X", mode, 2, 1, 1, 1))
            for _ in range(2):
                data.extend(struct.pack(">9d", 2.0, 2.0, 0.01, 2.0, 0.0, 0.0, -2.0, 0.0, 0.0))

        def compare(packet):
            scores = cf.Scores()
            cf.check(io.BytesIO(packet), row, ref, scores)
            return scores.report()["outside"]

        self.assertEqual(compare(data), {})
        for idx, name in [(0, "Total"), (1, "Heavy"), (2, "Scale"), (3, "Gradient")]:
            other = data.copy()
            struct.pack_into(">d", other, 17 + 8 * idx, 0.1)
            self.assertEqual(compare(other)["default" + name], 1)
        for idx, x in [(0, math.nan), (1, math.inf), (2, 0.0), (3, math.inf)]:
            other = data.copy()
            struct.pack_into(">d", other, 17 + 8 * idx, x)
            with self.assertRaises(ValueError):
                compare(other)
        with self.assertRaises(struct.error):
            compare(data[:-1])


if __name__ == "__main__":
    unittest.main()
