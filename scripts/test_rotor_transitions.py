"""Independent transition counts and negative controls for the paired trajectory screen."""

import itertools
import math
import unittest
from unittest.mock import patch

import rotor_transitions as study
from common import read, sha


class PathChecks(unittest.TestCase):
    def test_recorded_counts(self):
        source = read(study.SOURCE)
        report = read("reports/rotor-transitions.json")
        self.assertEqual(report["script"], sha(study.__file__))
        self.assertEqual(report["source"], sha(study.SOURCE))
        self.assertEqual(report["angles"], sha(study.ANGLES))
        self.assertEqual(report["audit"], sha(study.AUDIT))
        for key in ("jar", "pin", "raw", "blocks"):
            self.assertEqual(report[key], source[key])
        self.assertEqual(report["radius"], study.RADIUS)
        self.assertEqual(report["margin"], study.MARGIN)
        self.assertEqual(report["powerAtZero"], study.power())
        self.assertEqual(report["paths"], 49152)
        self.assertEqual(report["pairs"], 1327104)
        stopped = {
            (c["mode"], c["slot"]): c["counts"]
            for c in source["comparisons"]
            if c["state"] == 27
        }
        cells = iter(report["comparisons"])
        for mode in (2, 4):
            for slot in range(2, 29):
                batch = []
                for category in range(10):
                    c = next(cells)
                    self.assertEqual(
                        (c["mode"], c["slot"], c["category"]), (mode, slot, category)
                    )
                    x, y = c["counts"]
                    self.assertTrue(
                        all(type(v) is int and 0 <= v <= study.N for v in (x, y))
                    )
                    self.assertEqual(c["effect"], (x - y) / study.N)
                    self.assertIs(
                        c["inside"], abs(c["effect"]) + study.RADIUS < study.MARGIN
                    )
                    batch.append([x, y])
                self.assertEqual(batch[9], stopped[mode, slot - 1])
                for side in (0, 1):
                    self.assertEqual(
                        batch[8][side] + batch[9][side], stopped[mode, slot][side]
                    )
                    self.assertEqual(sum(row[side] for row in batch), study.N)
        self.assertIsNone(next(cells, None))
        self.assertIs(
            report["equivalent"], all(c["inside"] for c in report["comparisons"])
        )

    def test_every_pair(self):
        for a, b in itertools.product(range(27), repeat=2):

            def digits(n):
                prefix, z = divmod(n, 3)
                x, y = divmod(prefix, 3)
                return x, y, z

            binary = "".join(
                "0" if x == y else "1" for x, y in zip(digits(a), digits(b))
            )
            result = list(study.changes([a, b] + [27] * 26))
            self.assertEqual(result, [int(binary, 2), 8] + [9] * 25)

    def test_rejections(self):
        for bad in ([0] * 28, [27] * 28, [0] + [27] * 26, [0, 27, 1] + [27] * 25):
            with self.assertRaises(ValueError):
                list(study.changes(bad))
        for value in (-1, 28, False, 1.0):
            with self.assertRaises(ValueError):
                list(study.changes([0, value] + [27] * 26))
        with self.assertRaises(ValueError):
            study.summarize([])

    def test_design(self):
        self.assertGreater(study.power(), 0.99)
        self.assertEqual(study.RADIUS, math.sqrt(math.log(108000) / 6144))
        self.assertEqual(study.MARGIN, 0.09)

    def test_same_marginals(self):
        # Alternate two starting states across seed slots. The second traversal switches
        # at the chlorine end while the first traversal remains in the starting state.
        def rows():
            left, right = study.protocol.cases
            for mode in study.protocol.MODES:
                for start in (0, 1) * (study.N // 2):
                    yield mode, left, [start, start] + [27] * 26
                    yield mode, right, [start, 1 - start] + [27] * 26

        report = study.summarize(rows())
        self.assertFalse(report["equivalent"])
        self.assertEqual(len(report["comparisons"]), 540)
        for offset in (0, 270):
            cells = report["comparisons"][offset : offset + 270]
            self.assertEqual([c["effect"] for c in cells[:2]], [1, -1])
            self.assertEqual(
                [i for i, c in enumerate(cells) if not c["inside"]], [0, 1]
            )
            self.assertEqual(cells[18]["counts"], [study.N, study.N])
            self.assertEqual(cells[29]["counts"], [study.N, study.N])

    def test_replay(self):
        raw = bytes([0] + [27] * 27) * 4

        def read(lines, seed, mode, name):
            return [(next(lines), 0)] + [(27, 0)] * 27

        with (
            patch.object(study.protocol, "stream", read),
            patch.object(study.protocol, "SEEDS", (7,)),
            patch.object(study, "N", 1),
        ):
            self.assertEqual(len(list(study.trajectories(iter([0] * 4), raw))), 4)
            for lines, data in (
                ([0] * 4, raw[:-1]),
                ([0] * 5, raw),
                ([0, 0, 1, 0], raw),
            ):
                with self.assertRaises(ValueError):
                    list(study.trajectories(iter(lines), data))


if __name__ == "__main__":
    unittest.main()
