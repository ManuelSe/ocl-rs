"""Negative controls for the candidate-only comparison."""

import unittest

import candidate
import challenge
from common import read


class CandidateComparison(unittest.TestCase):
    def test_strict_default(self):
        expected = candidate.expected_outcomes([])
        self.assertEqual(challenge.methods() - {"PilotTest.origin"}, set(expected))
        self.assertEqual({"pass"}, set(expected.values()))
        candidate.compare_tests(expected, expected.copy())

    def test_registry(self):
        for ids in (["graph-001", "graph-001"], ["not-a-finding"]):
            with self.subTest(ids=ids), self.assertRaises(ValueError):
                candidate.expected_outcomes(ids)

    def test_related_substitution_failures(self):
        expected = candidate.expected_outcomes(["io-006"])
        self.assertEqual(5, sum(v != "pass" for v in expected.values()))
        self.assertEqual("pass", expected["MolSubstitutionAuditTest.neighboursAndReuse"])
        for key, value in expected.items():
            if value != "pass":
                with self.assertRaises(ValueError):
                    candidate.compare_tests(expected, {**expected, key: "pass"})

    def test_single_failure(self):
        item = read(challenge.folder / "open.json")[0]
        test, control = item["test"], item["control"]
        failure = read(challenge.folder / "observations.json")[test]
        expected = candidate.expected_outcomes([item["id"]])
        self.assertEqual({test: failure}, {k: v for k, v in expected.items() if v != "pass"})
        candidate.compare_tests(expected, expected.copy())
        missing = expected.copy()
        del missing[control]
        for actual in (
            missing,
            dict(expected, extra="pass"),
            {**expected, test: "pass"},
            {**expected, test: failure + "0"},
            {**expected, control: failure},
        ):
            with self.assertRaises(ValueError):
                candidate.compare_tests(expected, actual)


if __name__ == "__main__":
    unittest.main()
