"""Synthetic docking traces with a two-way tie across the third position."""

import itertools
from pathlib import Path
import tempfile
import unittest

from analyze_ties import analyze


def line(mode, number, selection):
    prefix = [str(number), "0" * 192]
    if mode != "raw":
        prefix += [f"r{d}/{i}" for i, d in enumerate([0, 1, 2, 2, 3, 4, 5, 6, 7])]
        prefix += [f"s{i}" for i in selection]
    return " ".join(prefix + [f"p{i}/{i:064x}" for i in selection]) + "\n"


class TestDocking(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        groups = [tuple(range(9)), *itertools.combinations(range(9), 3)]
        (self.root / "subsets").write_text(
            "".join(line("subsets", sum(1 << i for i in g), g) for g in groups)
        )
        for mode in ("ordered", "raw", "trace"):
            (self.root / mode).write_text(
                "".join(
                    line(mode, i, [0, 1, 2 if mode == "ordered" else 2 + i % 2]) for i in range(20)
                )
            )

    def change(self, mode, row, error):
        path = self.root / mode
        path.write_text(row + "".join(path.read_text().splitlines(keepends=True)[1:]))
        with self.assertRaisesRegex(ValueError, error):
            analyze(self.root)

    def test_valid(self):
        r = analyze(self.root)
        self.assertEqual(r["observed"], dict(ordered=1, raw=2, trace=2))
        self.assertEqual(r["eligible"], 2)

    def test_cutoff(self):
        self.change("raw", line("raw", 0, [0, 1, 4]), "cutoff")

    def test_encounter(self):
        self.change("ordered", line("ordered", 0, [0, 1, 3]), "encounter order")

    def test_score(self):
        self.change("raw", line("raw", 0, [0, 1, 2]).replace("p1/", "p1.1/"), "energy")

    def test_selection(self):
        self.change("trace", line("trace", 0, [0, 1, 2]).replace("s2 ", "s3 "), "traced order")

    def test_input(self):
        self.change(
            "raw", line("raw", 0, [0, 1, 2]).replace("0" * 192, "1" * 192), "changing geometry"
        )

    def test_pose(self):
        self.change("raw", line("raw", 0, [0, 1, 2]).replace("2\n", "9\n"), "unseen pose")


if __name__ == "__main__":
    unittest.main()
