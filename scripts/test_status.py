"""Coverage readout for the checked-in Java scope report."""
import unittest
from unittest.mock import patch

from project import coverage_summary, lock


@patch("project.sha", return_value="current")
class StatusTest(unittest.TestCase):
    def setUp(self):
        self.report = dict(
            inventory="current",
            tests="current",
            classification="current",
            pin=lock["sha"],
            groups={
                "one": dict(declarations=4, public=2, explicit=2, entered=1, both=1),
                "two": dict(declarations=9, public=8, explicit=1, entered=4, both=1),
            },
        )

    def test_weighted_totals(self, _):
        self.assertEqual(
            coverage_summary(self.report, {"public": 13}),
            "Public methods and constructors | explicit 3/10 (30.0%)"
            " | entered 5/10 (50.0%) | both 2/10 (20.0%)",
        )

    def test_stale(self, _):
        for key in ("inventory", "tests", "classification", "pin"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                coverage_summary(dict(self.report, **{key: "old"}), {"public": 13})
        with self.assertRaises(ValueError):
            coverage_summary(self.report, {"public": 12})

    def test_bad_overlap(self, _):
        for value in (-1, 0, 2, True):
            self.report["groups"]["one"]["both"] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                coverage_summary(self.report, {"public": 13})


if __name__ == "__main__":
    unittest.main()
