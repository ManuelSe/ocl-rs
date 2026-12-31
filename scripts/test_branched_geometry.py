"""Map-oriented geometry controls, independent of the grant selection."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from branched_geometry import check, parse, relation, sha


class TestBranchedGeometry(unittest.TestCase):
    def test_map_orientation(self):
        # F and Cl are on opposite sides. Either or both can be the lower map.
        for left, right in [(1, 4), (6, 4), (1, 5), (6, 5)]:
            l = f"[F:{left}]"
            r = f"[Cl:{right}]"
            c = f"[C:2]([Br:{7-left}])"
            d = f"[C:3]([I:{9-right}])"
            count = (left == 1) + (right == 4)
            for backwards, parts in enumerate([(l, c, d, r), (r, d, c, l)]):
                a, b, x, y = parts
                for mark, opposite in [("/", True), ("\\", False)]:
                    s = f"{a}/{b}={x}{mark}{y}"
                    actual = relation(parse(s), [2, 3], [[1, 6], [4, 5]])
                    self.assertEqual(
                        actual,
                        (
                            (2 if opposite else 1) if count == 1 else (1 if opposite else 2),
                            count,
                            bool(backwards),
                        ),
                    )

    def test_hydrogens(self):
        site = "[CH3:1]/[C:2]([CH2:6][OH:7])=[CH:3]/[Cl:4]"
        outer = [[1, 6], [0, 4]]
        self.assertEqual(relation(parse(site), [2, 3], outer), (2, 1, False))
        for damaged in [
            site.replace("[CH2:6][OH:7]", "[CH3:6]"),
            site.replace("/[Cl:4]", "[Cl:4]"),
            site.replace("[CH3:1]", "[CH3:6]"),
            site.replace("[CH:3]", "[C:3]"),
            site.replace("[Cl:4]", "[Cl:5]"),
            site.replace("[CH3:1]", "C"),
        ]:
            with self.assertRaises(ValueError):
                relation(parse(damaged), [2, 3], outer)

    def test_records(self):
        with TemporaryDirectory() as work:
            folder = Path(work)
            s = "[F:1]/[C:2]([Br:6])=[CH:3]/[Cl:4]"
            text = folder / "inputs.tsv"
            text.write_text(f"13\t{s}>>{s}\n")
            sites = folder / "sites.jsonl"
            manifest = folder / "manifest.json"
            for p in [2, 1]:
                sites.write_text(
                    json.dumps(dict(row=13, sites=[[[2, 3], [[1, 6], [0, 4]], p, 2]])) + "\n"
                )
                manifest.write_text(json.dumps(dict(inputs=sha(text), sites=sha(sites))))
                result = check(folder, manifest)
                self.assertEqual(len(result["failures"]), 0 if p == 2 else 2)
                self.assertEqual(result["counts"]["same"], 2 if p == 2 else 1)
                self.assertEqual(result["counts"]["reversed"], 2 if p == 2 else 1)
            text.write_text("")
            with self.assertRaises(ValueError):
                check(folder, manifest)


if __name__ == "__main__":
    unittest.main()
