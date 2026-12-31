"""Synthetic controls by default. Enable capture-based controls with --captures."""

from hashlib import sha256
from math import sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
import sys
import unittest
from unittest.mock import patch

import population_replay as audit
from common import dump, loads, read

ROOT = None
if __name__ == "__main__" and "--captures" in sys.argv:
    idx = sys.argv.index("--captures")
    ROOT = Path(sys.argv[idx + 1])
    del sys.argv[idx : idx + 2]


class Geometry(unittest.TestCase):
    def test_ideal(self):
        # Look along +x. The left substituent projects along +y.
        start = [(-0.5, sqrt(2), 0), (0, 0, 0), (1.5, 0, 0)]
        for k, (y, z) in enumerate([(-1, 0), (0.5, sqrt(3) / 2), (0.5, -sqrt(3) / 2)]):
            right = (2, sqrt(2) * y, sqrt(2) * z)
            self.assertEqual(k, audit.basin(start + [right]))
        for right in [(2, sqrt(2), 0), (2, 0, 0), (2, 0, 1), (2, 0, -1)]:
            with self.assertRaises(ValueError):
                audit.basin(start + [right])
        with self.assertRaises(ValueError):
            audit.basin([(0, 0, 0)] * 4)

    def test_stereo(self):
        for name, sign in [("E-pentene", -1), ("Z-pentene", 1)]:
            coords = [0, 1, 0, 0, 0, 0, 1, 0, 0, 1, sign, 0]
            audit.geometry(name, coords)
            coords[-2] *= -1
            with self.assertRaisesRegex(ValueError, "alkene"):
                audit.geometry(name, coords)

    def test_seeds(self):
        # Cross-checked against JDK 21 SplittableRandom, one decimal long per LF line.
        seq = [
            seed
            for start, n in ((20261220, 1024), (20261222, 64), (20261223, 64))
            for seed in audit.seeds(start, n)
        ]
        data = "".join(f"{seed}\n" for seed in seq).encode("ascii")
        self.assertEqual(
            "0924354ec0ec0dd545a4fbe2d2619a515c30bdbe17f615f396bc6687d7c3783b",
            sha256(data).hexdigest(),
        )
        self.assertEqual(1152, len(set(seq)))
        self.assertFalse(set(seq) & {0, 7, 53, 212})

    def test_pair_files(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            a, b = [root / f"population-{i}.jsonl" for i in (1, 2)]
            a.write_bytes(b"abc")
            with self.assertRaisesRegex(ValueError, "missing"):
                audit.replay(root)
            b.symlink_to(a)
            with self.assertRaisesRegex(ValueError, "linked"):
                audit.replay(root)
            b.unlink()
            b.hardlink_to(a)
            with self.assertRaisesRegex(ValueError, "aliased"):
                audit.replay(root)
            b.unlink()
            b.write_bytes(b"def")
            with self.assertRaisesRegex(ValueError, "mismatch"):
                audit.replay(root)
            b.write_bytes(b"abc")
            with self.assertRaisesRegex(ValueError, "changed population bytes"):
                audit.replay(root)


class Captures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {
            m: [loads(line) for line in (ROOT / f"{m}-1.jsonl").read_bytes().splitlines()]
            for m in audit.MODES
        }
        cls.h = cls.rows["holdout"]
        cls.p = cls.rows["population"]

    def test_exact(self):
        self.assertEqual(audit.replay(ROOT)["observed"], read(audit.MANIFEST))

    def test_holdout_schedule(self):
        labels = list(dict.fromkeys(x["seed"] for x in self.h))
        changed = [dict(x, seed=x["seed"] + 1) for x in self.h]
        reverse = sorted(self.h, key=lambda x: -labels.index(x["seed"]))
        for rows in (changed, reverse):
            with self.assertRaisesRegex(ValueError, "seed schedule"):
                audit.inspect(rows, "holdout")

    def test_stress_schedule(self):
        rows = [dict(x, seed=x["seed"] - 1) for x in self.rows["stress"]]
        with self.assertRaisesRegex(ValueError, "seed schedule"):
            audit.inspect(rows, "stress")

    def test_swapped_draws_and_bins(self):
        a = self.p[-1025]
        j = next(i for i in range(-1024, -1) if self.p[i][1] != a[1])
        for column, reason in [(0, "seed"), (1, "basin"), (2, "basin")]:
            rows = list(self.p)
            rows[-1025], rows[j] = list(a), list(self.p[j])
            rows[-1025][column], rows[j][column] = rows[j][column], rows[-1025][column]
            with self.assertRaisesRegex(ValueError, "first-return " + reason):
                audit.inspect(rows, "population")

    def test_bad_distribution(self):
        rows = [list(r) for r in self.p[-1025:-1]]
        for row in rows:
            row[1:] = rows[0][1:]
        counts = [0, 0, 0]
        counts[rows[0][1]] = 1024
        with self.assertRaisesRegex(ValueError, "balance"):
            audit.first_returns(rows, counts)

    def test_damaged_frames(self):
        for changes, reason in [
            (dict(initialEnergy=True, finalEnergy=False), "energy type"),
            (dict(initialEnergy=float("inf")), "energy type"),
            (dict(seed=float(self.h[1]["seed"])), "frame seed"),
            (dict(extra=True), "fields"),
            (dict(raw=[-x for x in self.h[1]["raw"]]), "alcohol configuration"),
        ]:
            rows = list(self.h)
            rows[1] = dict(rows[1], **changes)
            with self.assertRaisesRegex(ValueError, reason):
                audit.inspect(rows, "holdout")

    def test_relabelled_development_frames(self):
        other = [x for x in self.rows["stress"] if x["id"].startswith("alcohol-")]
        copied = [dict(a, seed=b["seed"]) for a, b in zip(other, self.h, strict=True)]
        self.assertNotEqual(copied, self.h)
        # Geometry and the declared IDs alone cannot certify which seed produced a frame.
        self.assertEqual(audit.inspect(copied, "holdout"), audit.inspect(self.h, "holdout"))
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for mode in audit.MODES:
                for i in (1, 2):
                    name = f"{mode}-{i}.jsonl"
                    if mode == "holdout":
                        (root / name).write_text("".join(dump(row) + "\n" for row in copied))
                    else:
                        shutil.copyfile(ROOT / name, root / name)
            with self.assertRaisesRegex(ValueError, "changed holdout bytes"):
                audit.replay(root)

    def test_rebound_summary(self):
        with TemporaryDirectory() as directory:
            p = Path(directory) / "manifest.json"
            data = read(audit.MANIFEST)
            data["stress"]["streams"] -= 1
            p.write_text(dump(data))
            with patch.object(audit, "MANIFEST", p), self.assertRaisesRegex(
                ValueError, "changed summary"
            ):
                audit.replay(ROOT)


def load_tests(loader, tests, pattern):
    if ROOT is None:
        print("Synthetic controls only. Use --captures DIR for local replay.", file=sys.stderr)
        return loader.loadTestsFromTestCase(Geometry)
    return tests


if __name__ == "__main__":
    unittest.main()
