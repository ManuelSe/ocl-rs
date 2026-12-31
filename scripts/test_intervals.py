"""Controls for empty panels, manifest overlap and discrepant bond inventories."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from interval_summary import aggregate, edits, register, sha
from pubchem_trial import predictions


class Intervals(unittest.TestCase):
    def setUp(self):
        t = TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root = Path(t.name)
        self.src = self.root / "source"
        self.dest = self.root / "diff"

    def manifest(self, key, side="development", cid=25000001, seen=None):
        self.src.write_text(f"{cid}\t{key:064x}\t{side}\t{2:064x}\n")
        meta = dict(
            manifest=sha(self.src),
            groups={side: 1},
            records={
                side: 1,
                "holdout": int(side == "holdout"),
                "development": int(side == "development"),
            },
        )
        return register(self.src, 25, meta, {} if seen is None else seen)

    def test_groups(self):
        seen = {}
        self.assertFalse(self.manifest(1, seen=seen))
        self.assertEqual(self.manifest(1, seen=seen), {"development": 1})
        self.assertEqual(self.manifest(5, "holdout", seen=seen), {})
        with self.assertRaisesRegex(ValueError, "leakage"):
            self.manifest(1, seen={f"{1:064x}": "holdout"})
        with self.assertRaisesRegex(ValueError, "partition"):
            self.manifest(5)
        for cid in (25000000, 25500001):
            with self.assertRaisesRegex(ValueError, "range"):
                self.manifest(1, cid=cid)

    def test_empty(self):
        self.src.write_bytes(b"")
        result = predictions(self.src, self.root / "sites", "binding")
        self.assertIn("molecules", result["counts"])
        self.assertEqual(result["counts"]["molecules"], 0)
        self.assertEqual(result["predictions"], sha(self.src))

    def test_conflicts(self):
        for entry, n in [("55\t3\tcharge", 3), ("55\t3\torder", 2), ("55\t0\torder", 0)]:
            self.dest.write_text(entry + "\n")
            with self.assertRaises(ValueError):
                edits(self.src, self.dest, n)

    def test_disjoint_counts(self):
        def row(n):
            return dict(
                split=dict(records=dict(development=1)),
                graph=dict(counts=dict(agree=1)),
                centres=dict(
                    selection=dict(counts=dict(molecules=n)),
                    radial=dict(different=n),
                    angular=dict(agree=n),
                    states=dict(missing=n),
                ),
                parity=dict(counts=dict(same=n)),
            )

        result = aggregate({"a": row(0), "b": row(1)})
        self.assertEqual(result["records"]["development"], 2)
        self.assertEqual(result["selection"]["molecules"], 1)
        self.assertEqual(result["radial"], {"different": 1})
        self.assertEqual(result["angular"], {"agree": 1})


if __name__ == "__main__":
    unittest.main()
