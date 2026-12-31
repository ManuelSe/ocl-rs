"""An impact report never authorizes an outcome change."""

from unittest import TestCase, main
from line_trial import differences


class Portable(TestCase):
    def test_unchanged(self):
        self.assertEqual({}, differences({"a": "pass"}, {"a": "pass"}))

    def test_set(self):
        for actual in ({}, {"a": "pass", "b": "pass"}, {"b": "pass"}):
            with self.assertRaisesRegex(ValueError, "test set"):
                differences({"a": "pass"}, actual)

    def test_exact(self):
        expected = {"a": "pass", "b": "failure at 12", "c": "pass"}
        actual = {"a": "failure at 14", "b": "failure at 16", "c": "pass"}
        drift = differences(expected, actual)
        self.assertEqual(set(drift), {"a", "b"})
        self.assertEqual(drift["b"], {"expected": expected["b"], "actual": actual["b"]})


if __name__ == "__main__":
    main()
