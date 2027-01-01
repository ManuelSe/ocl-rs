"""Synthetic chain controls for the paired four-rotor analysis."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from itertools import combinations
from unittest.mock import patch
import numpy as np

import four_rotors as f


def records():
    coords = [[1.5 * ((i + 1) // 2), 1.5 * (i // 2), 0] for i in range(7)]
    for mode in f.MODES:
        for name, path in zip(f.plan.CASES, f.PATHS, strict=True):
            fields = []
            for i in range(7):
                j = path.index(i)
                fields.extend([17 if j == 6 else 6, *coords[j]])
            fields.extend(
                int(abs(path.index(i) - path.index(j)) == 1) for i, j in combinations(range(7), 2)
            )
            for slot in range(1, 83):
                rest = "exhausted" if slot > 1 else " ".join(map(str, fields))
                yield f"{mode} {slot} 37 {name} {rest}\n".encode()


class FourRotors(unittest.TestCase):
    def test_anti(self):
        a, ties = f.block(records(), [37])
        self.assertEqual(ties, 0)
        self.assertTrue((a[:, :, :, 0] == [0, 8]).all())
        self.assertTrue((a[:, :, :, 1:] == [81, 0]).all())

    def test_reject(self):
        rows = list(records())
        altered = rows[0].split()
        for i, value in [
            (0, b"4"),
            (1, b"2"),
            (2, b"38"),
            (3, b"CCCCCCC"),
            (4, b"1"),
            (5, b"nan"),
            (6, b"inf"),
            (9, b"0"),
            (32, b"0"),
            (33, b"1"),
        ]:
            with self.subTest(field=i):
                changed = altered.copy()
                changed[i] = value
                with self.assertRaises(ValueError):
                    f.block(iter([b" ".join(changed) + b"\n", *rows[1:]]), [37])
        for i, line in [
            (0, b"2 1 37 CCCCCCCl exhausted\n"),
            (2, rows[0].replace(b"2 1 ", b"2 3 ", 1)),
            (0, rows[0][:-1]),
            (0, b" ".join(altered[:-1]) + b"\n"),
        ]:
            broken = rows.copy()
            broken[i] = line
            with self.assertRaises(ValueError):
                f.block(iter(broken), [37])
        with self.assertRaises(ValueError):
            f.block(iter(rows[:-1]), [37])

    def test_repeated_capture(self):
        with TemporaryDirectory() as directory:
            p = Path(directory) / "second"
            p.write_bytes(b"sample")
            digest = sha256(b"sample").hexdigest()
            f.check_repeat(p, digest)
            p.write_bytes(b"samplE")
            with self.assertRaisesRegex(ValueError, "second capture"):
                f.check_repeat(p, digest)

    def test_strict_endpoints(self):
        xyz = np.array(
            [[[distance * i / 6, 1.2 * (i % 2), 0] for i in range(7)] for distance in [4, 5, 6, 7]]
        )
        state, mask, ties = f.events(xyz)
        self.assertEqual(ties, 0)
        self.assertEqual(state.tolist(), [0] * 4)
        self.assertEqual(mask.tolist(), [14, 12, 8, 0])

    def test_all_digits(self):
        from test_four_rotor_audit import synthetic

        rows, expected = synthetic()
        actual, ties = f.block(
            iter((line + "\n").encode() for line in rows), [int(rows[0].split()[2])]
        )
        self.assertEqual(ties, 0)
        self.assertEqual(actual.tobytes(), expected)

    def test_power(self):
        self.assertGreater(f.plan.plan(), 0.99)
        self.assertEqual(f.plan.EFFECTS, 42312)
        self.assertAlmostEqual(f.plan.RADIUS, 0.04412664792438586)

    def test_margin(self):
        a, _ = f.block(records(), [37])
        t = np.repeat(a, 20, axis=0)
        with patch.object(f.plan, "N", 20), patch.object(f.plan, "RADIUS", 0.025), patch.object(
            f.plan, "MARGIN", 0.125
        ):
            t[0, 0, 0, 0] = [1, 12]
            self.assertFalse(f.summarize(t)["failures"])
            t[1, 0, 0, 0] = [1, 12]
            out = f.summarize(t)
            self.assertEqual(out["maxGap"], 2)
            self.assertEqual(
                out["failures"], [[2, 0, b, 1, e, 2] for b in [1, 2] for e in [0, 1, 84]]
            )


if __name__ == "__main__":
    unittest.main()
