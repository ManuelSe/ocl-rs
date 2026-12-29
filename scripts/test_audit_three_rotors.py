"""Audit sensitivity to exchanged inputs, missing slots and false equivalence."""

import unittest
from copy import deepcopy
from unittest.mock import patch

import audit_three_rotors as audit
import three_rotors as study
from test_three_rotors import synthetic


class Recount(unittest.TestCase):
    def test_cells(self):
        # Each input order returns three poses before exhaustion.
        records = [s for mode in (2, 4) for name in study.cases for s in synthetic(mode, name, 3)]
        power = study.plan()
        with patch.object(study, "SEEDS", (17,)), patch.object(study, "plan", return_value=power):
            report = study.inspect(iter(records))
        rows = [[0, 0]]
        for _ in range(2):
            for slot in range(28):
                for state in range(28):
                    expected = 12288 if state == (0 if slot < 3 else 27) else 0
                    rows.append([expected, expected])
        report.update(frames=12*12288, exhausted=100*12288)
        for cell in report["comparisons"]:
            cell["counts"] = [v*12288 for v in cell["counts"]]
        audit.check(report, rows)
        for field, value in (("frames", 1), ("equivalent", False), ("radius", .01)):
            with self.assertRaises(ValueError):
                audit.check(dict(report, **{field:value}), rows)
        bad = deepcopy(report)
        bad["comparisons"][1]["inside"] = False
        with self.assertRaises(ValueError):
            audit.check(bad, rows)
        with self.assertRaises(ValueError):
            audit.check(report, rows[:-1])
        rows[1][0] -= 1
        rows[2][0] += 1
        with self.assertRaises(ValueError):
            audit.check(report, rows)


if __name__ == "__main__":
    unittest.main()
