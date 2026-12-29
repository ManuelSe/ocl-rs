"""Hand-constructed paths keep return order, sector sets and spans separate."""

import unittest
from unittest.mock import patch

import three_paths as paths
from test_three_rotors import synthetic


class ThreePathsTest(unittest.TestCase):
    def test_mapping_and_stop(self):
        for name in paths.study.cases:
            samples = paths.poses(synthetic(2, name, 1), 17, 2, name)
            self.assertEqual(len(samples), 1)
            state, distance = samples[0]
            self.assertEqual(distance, 5.)
            self.assertEqual(paths.path(samples)[2], {(state, paths.study.EXHAUSTED): 1})

    def test_permutation(self):
        a = [(0, 1.), (1, 2.), (2, 3.)]
        b = [a[0], a[2], a[1]]
        counts, prefix, peak = paths.compare(a, b)
        self.assertEqual((counts, prefix, peak), paths.compare(b, a))
        self.assertEqual((prefix, peak, counts["sameSlot"], counts["matched"]), (1, 0., 1, 3))
        for key in ("sequenceChanged", "edgesChanged"):
            self.assertEqual(counts[key], 1)
        for key in ("countsChanged", "setChanged", "lengthChanged", "repeats"):
            self.assertEqual(counts[key], 0)

    def test_multiplicity_and_exhaustion(self):
        a = [(0, 1.), (1, 2.)]
        counts, prefix, peak = paths.compare(a, a + [a[0]])
        self.assertEqual((prefix, peak, counts["setChanged"]), (2, 0., 0))
        for key in ("countsChanged", "oneSlot", "lengthChanged", "unmatched", "repeats"):
            self.assertEqual(counts[key], 1)

    def test_ordinal_and_thresholds(self):
        a = [(0, 1.), (0, 3.), (1, 2.)]
        b = [(0, 1.0625), (0, 3.125), (2, 2.)]
        counts, prefix, peak = paths.compare(a, b)
        self.assertEqual((prefix, peak, counts["unmatched"]), (2, .125, 2))
        self.assertEqual((counts["above005"], counts["above010"]), (2, 1))
        counts, _, _ = paths.compare([(1, 0.), (2, 0.)], [(1, .05), (2, .1)])
        self.assertEqual((counts["above005"], counts["above010"]), (1, 0))

    def test_independent_recount(self):
        a, b = [(1, 1.), (2, 2.)], [(1, 1.), (3, 2.)]
        counts, prefix, peak = paths.compare(a, b)
        report = dict(totals={2: counts}, prefix={2: {prefix: 1}}, maximum={2: peak})
        row = "1 0 1 2 1 2 0 0 0 0."
        hist = str([0, 1] + [0] * 26)
        with patch.object(paths.study, "MODES", (2, 4)), patch.object(paths.study, "N", 1):
            for group in report.values():
                group[4] = group[2]
            report.update(largeSeeds=0, largeBySector={})
            tail = str([0] * 28)
            paths.check_independent(report, [row, hist] * 2 + [tail])
            with self.assertRaises(ValueError):
                paths.check_independent(report, [row, hist] * 2 + [hist])
            for pair in (("0" + row[1:], hist), (row, str([1] + [0] * 27)),
                         (row + "125", hist)):
                with self.assertRaises(ValueError):
                    paths.check_independent(report, [row, hist, *pair, tail])

    def test_invalid_capture(self):
        with self.assertRaises(ValueError):
            paths.poses(synthetic(2, "CCCCCCl"), 18, 2, "CCCCCCl")
        with self.assertRaises(ValueError):
            paths.check_independent({}, [])


if __name__ == "__main__":
    unittest.main()
