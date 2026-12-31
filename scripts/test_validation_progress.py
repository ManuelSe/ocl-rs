"""Negative controls for progress comparisons. No git history is needed."""

import json
import unittest
from copy import deepcopy
from validation_progress import compare, digest, summarize


class CompareProgress(unittest.TestCase):
    def setUp(self):
        self.classifier = digest(b"version")
        row = dict(
            declarations=4,
            public=3,
            explicit=2,
            entered=2,
            both=1,
            line=2,
            lineTotal=7,
            branch=1,
            branchTotal=4,
        )
        self.data = {
            "inventory/generated.json": {"summary": dict(public=8, components=2, complete=0)},
            "inventory/test-api.json": {
                "Runner.main": [],
                "StateTrace.main": [],
                "Sample.x": ["a"],
            },
            "upstream/upstream.lock": {"sha": "p"},
            "reports/scope.json": dict(
                jar="j",
                pin="p",
                classification=self.classifier,
                groups=dict(graph=row, coordinates=dict(row)),
                components=dict(total=2, withEntries=2, withCalls=2, allCalledAndEntered=[]),
            ),
            "reports/reach.json": dict(
                jar="j", pin="p", totals=dict(public=6, explicit=4, entered=4, both=2)
            ),
            "reports/graph-mutations.json": dict(
                jar="j", killed=[dict(case="a", caught="charge", source="v")]
            ),
            "reports/domain-mutations.json": dict(
                jar="j",
                killed=[
                    dict(
                        owner="coords/InventorTemplate",
                        test="scale",
                        assertion="distance",
                        mutated="m",
                    )
                ],
            ),
        }
        self.report = self.data["reports/scope.json"]
        bindings = {}
        for field, path in (
            ("inventory", "inventory/generated.json"),
            ("tests", "inventory/test-api.json"),
        ):
            bindings[path] = self.report[field] = digest(self.fetch(path))
        self.data["validation/review-inputs.json"] = dict(pin="p", files=dict(inventory=bindings))

    def fetch(self, path):
        return b"version" if path == "scripts/scope.py" else json.dumps(self.data[path]).encode()

    def read(self):
        return summarize(self.fetch, self.classifier)

    def test_changes_inside_existing_methods(self):
        left = self.read()
        self.assertEqual(left["totals"]["mappedTests"], 1)
        self.assertEqual(left["totals"]["mutants"], 2)
        self.assertEqual(left["domains"]["coordinates"]["mutants"], 1)
        self.report["groups"]["graph"].update(line=5, branch=3)
        right = self.read()
        result = compare(left, right)
        self.assertEqual(result["totals"]["entered"], 0)
        self.assertEqual(result["domains"]["graph"]["branch"], 2)
        self.assertEqual(compare(right, left)["totals"]["line"], -3)
        self.assertTrue(all(v == 0 for v in compare(left, left)["totals"].values()))

    def test_stale(self):
        for field in ("inventory", "tests", "classification", "pin", "jar"):
            with self.subTest(field=field):
                old = self.report[field]
                self.report[field] = "stale"
                with self.assertRaises(ValueError):
                    self.read()
                self.report[field] = old
        self.data["inventory/test-api.json"]["Another.y"] = []
        with self.assertRaises(ValueError):
            self.read()

    def test_impossible_overlap_and_counters(self):
        row = self.report["groups"]["coordinates"]
        for field, bad in (("both", 0), ("line", 8), ("entered", True), ("branch", -1)):
            old = row[field]
            row[field] = bad
            with self.subTest(field=field), self.assertRaises(ValueError):
                self.read()
            row[field] = old

    def test_inconsistent_reports(self):
        self.data["reports/reach.json"]["totals"]["entered"] += 1
        with self.assertRaisesRegex(ValueError, "reach"):
            self.read()

    def test_duplicate_mutant(self):
        self.data["reports/domain-mutations.json"]["killed"] *= 2
        with self.assertRaisesRegex(ValueError, "mutants"):
            self.read()

    def test_incompatible_comparisons(self):
        left = self.read()
        for field in ("pin", "jar", "domains"):
            right = deepcopy(left)
            right[field] = {}
            with self.subTest(field=field), self.assertRaises(ValueError):
                compare(left, right)
        right = deepcopy(left)
        right["domains"]["graph"]["lineTotal"] += 1
        with self.assertRaisesRegex(ValueError, "denominator"):
            compare(left, right)


if __name__ == "__main__":
    unittest.main()
