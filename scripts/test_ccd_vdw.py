"""Exercise the binary capture reader on a known H-O-O-H graph."""

from decimal import localcontext
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import ccd_vdw
from vdw_grid import parameters, pair, values, INITIAL


class Peroxide(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.file = Path(tmp.name) / "obs"
        self.row = dict(
            id="X",
            atoms=[
                [1, 0, 0, 0.0, 0.0, 0.0],
                [8, 0, 0, 0.4, -0.6, 0.8],
                [8, 0, 0, 0.6, -0.9, 2.2],
                [1, 0, 0, 1.0, -1.5, 3.0],
            ],
            bonds=[[0, 1, 1], [1, 2, 1], [2, 3, 1]],
        )
        with localcontext() as ctx:
            ctx.prec = 64
            h = parameters()[21]
            r, e = pair(h, h)
            energy, g, _ = values(4, r, e)
            radial = [float(a - b) for a, b in zip(g, INITIAL, strict=True)]
        self.packet = bytearray()
        for mode in range(2):
            self.packet += struct.pack(">HcBi4iB", 1, b"X", mode, 4, 21, 6, 6, 21, 1)
            for cutoff in (4, 100):
                self.packet += struct.pack(
                    ">4i16d",
                    cutoff,
                    1,
                    0,
                    3,
                    float(r),
                    float(e),
                    float(energy),
                    0.0,
                    *radial[:3],
                    *[0.0] * 6,
                    *radial[3:]
                )

    def inspect(self, data):
        self.file.write_bytes(data)
        with patch.object(ccd_vdw, "rows", return_value=[self.row]):
            return ccd_vdw.analyze(self.file, self.file)

    def test_valid(self):
        got = self.inspect(self.packet)
        self.assertEqual(
            got["counts"],
            {"atoms": 4, "records": 1, "100": 1, "4": 1, "components": 48, "fields": 4},
        )

    def test_damage(self):
        # Header 25 bytes. Four ints before the parameter and energy doubles.
        for pos, fmt, value in [
            (2, "c", b"Z"),
            (3, "B", 1),
            (8, "i", 6),
            (24, "B", 0),
            (25, "i", 5),
            (29, "i", 0),
            (33, "i", 1),
            (37, "i", 1),
            (41, "d", 0.0),
            (49, "d", 0.0),
            (57, "d", float("nan")),
            (65, "d", 1.0),
            (73, "d", 0.0),
            (97, "d", 1.0),
            (161, "d", 0.0),
        ]:
            copy = self.packet.copy()
            struct.pack_into(">" + fmt, copy, pos, value)
            with self.subTest(pos=pos), self.assertRaises(ValueError):
                self.inspect(copy)
        with self.assertRaises(struct.error):
            self.inspect(self.packet[:-1])
        with self.assertRaisesRegex(ValueError, "capture changed"):
            self.inspect(self.packet + b"x")

    def test_geometry(self):
        for coords, reason in [
            ([0.0, 0.0, 0.0], "coincident"),
            ([4.0, 0.0, 0.0], "cutoff"),
            ([float("inf"), 0.0, 0.0], "coordinates"),
        ]:
            self.row["atoms"][3][3:] = coords
            with self.assertRaisesRegex(ValueError, reason):
                self.inspect(self.packet)

    def test_missing(self):
        self.row["atoms"][0][3:] = [None] * 3
        data = b"".join(
            struct.pack(">HcBi4iB", 1, b"X", mode, 4, 21, 6, 6, 21, 0) for mode in range(2)
        )
        got = self.inspect(data)
        self.assertEqual(got["missing"], {"X": 1})
        self.assertNotIn("fields", got["counts"])
        with self.assertRaisesRegex(ValueError, "missing status"):
            self.inspect(self.packet)


if __name__ == "__main__":
    unittest.main()
