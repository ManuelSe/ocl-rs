"""Small controls for shared slash orientation and the observation comparator."""

import itertools
import json
from pathlib import Path
import tempfile
import unittest

from grant_alkenes import labels, adjacent, scan, sha
from alkene_compare import compare


class TestGeometry(unittest.TestCase):
    def test_conjugated(self):
        for a, b, c in itertools.product(("/", "\\"), repeat=3):
            src = f"[F:1]{a}[CH:2]=[CH:3]{b}[CH:4]=[CH:5]{c}[Cl:6]"
            inverted = src.translate(str.maketrans("/\\", "\\/"))
            expected = {(2, 3): 1 if a == b else 2, (4, 5): 1 if b == c else 2}
            self.assertEqual(labels(src), expected)
            self.assertEqual(labels(inverted), expected)
            self.assertEqual(adjacent((2, 3), scan(src)), [1, 4])
            self.assertEqual(adjacent((4, 5), scan(src)), [3, 6])

    def test_ring(self):
        self.assertIsNone(adjacent((2, 3), scan("[CH2:1]1/[CH:2]=[CH:3]/[CH2:4]CCCCC1")))
        self.assertFalse(labels("[F:1]/[CH:2]=[CH:3][Cl:4]"))

    def test_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            refs = root / "expected.jsonl"
            refs.write_text(json.dumps(dict(row=42, sites=[[[2, 3], [1, 4], 1, 2]])) + "\n")
            (root / "manifest.json").write_text(json.dumps(dict(expectations=sha(refs))))
            good = ["2:3:1:4:1:1", "2:3:1:4:2:2"] * 4
            for i, field in enumerate([good[0], "2:3:1:4:1:2", "2:3:1:4:2:1", "2:3:4:1:1:1", ""]):
                f = root / "capture"
                f.write_text("\t".join(["42", field, *good[1:]]) + "\n")
                counts = compare(root, f, root / f"diff{i}")["counts"]
                self.assertEqual(counts.get("difference", 0), int(i != 0))
                self.assertEqual(counts["Z"], 4)
                self.assertEqual(counts["E"], 4 - int(i != 0))


if __name__ == "__main__":
    unittest.main()
