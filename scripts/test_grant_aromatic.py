"""Control the site assignment, bond order and participant matching of the aromatic audit."""

from copy import deepcopy
import unittest
import json
from tempfile import TemporaryDirectory
from pathlib import Path
from grant_aromatic import check, audit, sha
from grant_graphs import molecule


def ring(n):
    a = (
        "".join(
            f"[CH:{i+1}]" + ("1" if not i else "") + ("=" if i % 2 == 0 else "") for i in range(n)
        )
        + "1"
    )
    b = deepcopy(molecule(a))
    for edge in b[1]:
        edge[2] = 3 - edge[2]
    return a, molecule(a), b


class TestAromatic(unittest.TestCase):
    def test_size(self):
        for n, status in [(4, "outside"), (6, "aromatic"), (8, "outside")]:
            s, a, b = ring(n)
            self.assertEqual(check(s, [a], [b], True), status)

    def test_labels(self):
        s, a, b = ring(6)
        for k, value in enumerate((99, "O", 1, 13)):
            c = deepcopy(b)
            c[0][1][k] = value
            self.assertEqual(check(s, [a], [c], False), "outside")
        b[0][0], b[0][1] = b[0][1], b[0][0]
        self.assertEqual(check(s, [a], [b], True), "outside")

    def test_weight(self):
        s, a, b = ring(6)
        b[1][0][2] = a[1][0][2]
        self.assertEqual(check(s, [a], [b], True), "outside")

    def test_audit(self):
        s, a, b = ring(6)
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            inputs, prior, capture, diff, summary, out = [
                folder / f for f in ("inputs.tsv", "prior.jsonl", "obs", "diff", "report", "out")
            ]
            inputs.write_text("1\t" + s + ">>" + s + "\n")
            reference = [[a], [], [a]]
            prior.write_text(json.dumps([1, reference]) + "\n")
            observed = [[b], [], [a]]
            capture.write_text(json.dumps([1, reference, observed, reference, reference]) + "\n")
            meta = dict(inputs=sha(inputs), prior=sha(prior))
            manifest = folder / "meta.json"
            manifest.write_text(json.dumps(meta))
            row = "1\t1\t0\tcycle\n"

            def seal(text):
                diff.write_text(text)
                pin = dict(
                    capture=sha(capture),
                    diff=sha(diff),
                    manifest=sha(manifest),
                    counts={"1/0/cycle": 1},
                )
                summary.write_text(json.dumps(dict(selection=meta, outcomes=dict(pin=pin))))

            def run():
                return audit(folder, capture, diff, out, summary, "pin")

            seal(row)
            self.assertEqual(run()["counts"], {"1/0/aromatic": 1})
            out.unlink()
            diff.write_text("")
            with self.assertRaisesRegex(ValueError, "native evidence"):
                run()
            for content, error in [
                ("", "scope"),
                (row + row, "duplicate"),
                (row.replace("1\t1", "2\t1"), "incomplete"),
            ]:
                seal(content)
                with self.assertRaisesRegex(ValueError, error):
                    run()
                out.unlink(missing_ok=True)
            b[1][0][2] = 3
            capture.write_text(json.dumps([1, reference, observed, reference, reference]) + "\n")
            seal(row)
            with self.assertRaisesRegex(ValueError, "unexplained shifts"):
                run()
            self.assertIn("outside", out.read_text())

    def test_components(self):
        for ordered in (True, False):
            self.assertEqual(check("C", [molecule("C")], [molecule("C.N")], ordered), "outside")
        s, a, b = ring(6)
        other = molecule("CC")
        for ordered, status in ((True, "outside"), (False, "aromatic")):
            self.assertEqual(check(s + ".CC", [a, other], [other, b], ordered), status)
        self.assertEqual(check(s + "." + s, [a, a], [b, other], False), "outside")


if __name__ == "__main__":
    unittest.main()
