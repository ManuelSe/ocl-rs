"""Linear peroxide with manually assigned 6-21 and 6-6 table rows."""

from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import ccd_bond_charge as bc


class Peroxide(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.file = Path(tmp.name) / "obs"
        self.row = dict(
            id="X",
            atoms=[[z, 0, 0, x, 0.0, 0.0] for z, x in zip([1, 8, 8, 1], [0, 1.1, 2.5, 3.6])],
            bonds=[[i, i + 1, 1] for i in range(3)],
        )
        data = self.data = bytearray()
        self.offset = {}

        def add(fmt, *args):
            data.extend(struct.pack(">" + fmt, *args))

        def values(name, total, heavy, g):
            self.offset.setdefault(name, len(data))
            add("14d", total, heavy, *(a for x in g for a in (x, 0.0, 0.0)))

        def stretch(k, x):
            f = 143.9325 * k
            return f * x * x * (1 - 2 * x + 7 * x * x / 3) / 2, f * x * (1 - 3 * x + 14 * x * x / 3)

        a, b = stretch(7.794, 0.128)
        c, d = stretch(4.088, -0.049)
        for mode in (0, 1):
            add("HcBi4ii", 1, b"X", mode, 4, 21, 6, 6, 21, 3)
            add("iidd", 2, 1, 4.088, 1.449)
            add("iidd", 1, 0, 7.794, 0.972)
            add("iidd", 2, 3, 7.794, 0.972)
            add("B", 1)
            values("bond", 2 * a + c, c, [-b, b - d, d - b, b])
            for power, name in [(1, "default"), (2, "local")]:
                add("iiiBBd", 1, 0, 3, 1, power == 2, 0.16 / power)
                e = 332.0716 * 0.75 * 0.16 / power / 3.65**power
                g = power * e / 3.65
                values(name, e, 0, [g, 0, 0, -g])

    def inspect(self, data):
        self.file.write_bytes(data)
        with patch.object(bc, "rows", return_value=[self.row]):
            return bc.analyze(self.file, self.file)

    def test_valid(self):
        counts = self.inspect(self.data)["counts"]
        self.assertEqual(
            [counts[k] for k in ("bond", "default14", "local14", "components")], [3, 1, 1, 72]
        )

    def test_damaged(self):
        for pos, fmt, value in [
            (24, "i", 4),
            (28, "i", 0),
            (36, "d", 4.0),
            (44, "d", 1.5),
            (100, "B", 0),
            *((self.offset[k] - i, "B", 0) for k, i in [("default", 10), ("local", 9)]),
            (self.offset["local"] - 8, "d", 0.16),
            *((pos + i, "d", float("nan")) for pos in self.offset.values() for i in (0, 8, 16, 40)),
        ]:
            with self.subTest(pos=pos), self.assertRaises(ValueError):
                data = self.data.copy()
                struct.pack_into(">" + fmt, data, pos, value)
                self.inspect(data)
        with self.assertRaises(struct.error):
            self.inspect(self.data[:-1])
        with self.assertRaisesRegex(ValueError, "capture changed"):
            self.inspect(self.data + b"x")

    def test_missing(self):
        self.row["atoms"][0][3:] = [None] * 3
        part = len(self.data) // 2
        data = b"".join(self.data[i : i + 100] + b"\0" for i in (0, part))
        self.assertEqual(self.inspect(data)["missing"], {"X": 1})
        data = bytearray(data)
        struct.pack_into(">d", data, 36, 1.0)
        with self.assertRaisesRegex(ValueError, "kb"):
            self.inspect(data)


if __name__ == "__main__":
    unittest.main()
