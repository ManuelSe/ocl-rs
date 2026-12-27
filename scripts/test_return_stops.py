"""Reconstruct diagnostic selection and check all six Java counters."""

from collections import Counter
from copy import deepcopy
import hashlib
import unittest

import return_stops
from common import Path, dump, read, require, sha


def selection():
    # Independently select every short stream and the first 16 full controls
    # for each traversal in each strategy. Preserve the archive order.
    result = []
    controls = Counter()
    for line in Path("reports/return-depth.txt").read_text().splitlines():
        key, states = line.split()
        for i, mode in enumerate((2, 3)):
            for j, name in enumerate(("CCCCC", "C(CCC)C", "CCCCCl", "ClCCCC")):
                start = 40 * i + 10 * j
                returned = states[start:start+10].index("9")
                if returned == 9:
                    if controls[i, j] == 16:
                        continue
                    controls[i, j] += 1
                result.append((f"{key} {mode} {name}", returned))
    require(len(controls) == 8 and set(controls.values()) == {16}, "incomplete controls")
    return result


def check(report, data, schedule):
    depth = read("reports/return-depth.json")
    inputs = "build common comparator first jar pin probe rotors runtime transitions".split()
    histogram = Counter()
    for row, (key, n) in zip(data.decode("ascii").splitlines(), schedule, strict=True):
        counters = (n, n, 9, 9, n, 0)
        require(row == key + " " + " ".join(map(str, counters)), "unexpected counters")
        histogram[counters] += 1
    counts = sorted([*key, value] for key, value in histogram.items())
    expected = dict(archive=sha("reports/return-depth.txt"), counts=counts,
                    digest=hashlib.sha256(data).hexdigest(), records=len(schedule),
                    inputs={k: depth[k] for k in inputs}, java=sha(return_stops.PROBE),
                    script=sha(return_stops.__file__))
    require(dump(report) == dump(expected), "archive summary")


class ReturnStopTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = read("reports/return-stops.json")
        cls.data = Path("reports/return-stops.txt").read_bytes()
        cls.schedule = selection()

    def test_counters(self):
        self.assertEqual(self.schedule, return_stops.requests())
        self.assertEqual(len(self.schedule), 1374)
        check(self.report, self.data, self.schedule)
        self.assertEqual(self.report["counts"], return_stops.check(self.schedule, self.data))

    def test_changes(self):
        rows = self.data.splitlines(keepends=True)
        first = rows[0].split()
        changes = [rows[1:], rows[::-1], rows + rows[:1]]
        for i in range(len(first)):
            changed = first.copy()
            changed[i] = b"1"
            self.assertNotEqual(first, changed)
            changes.append([b" ".join(changed) + b"\n", *rows[1:]])
        for altered in changes:
            data = b"".join(altered)
            report = dict(self.report, digest=hashlib.sha256(data).hexdigest())
            with self.assertRaises(ValueError):
                check(report, data, self.schedule)
        for name in self.report:
            report = deepcopy(self.report)
            if name == "counts":
                report[name][0][-2] = False
            else:
                del report[name]
            with self.assertRaises(ValueError):
                check(report, self.data, self.schedule)


if __name__ == "__main__":
    unittest.main()
