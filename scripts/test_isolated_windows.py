"""Selection and repeatability controls for the extra JVM windows."""

import unittest
from isolated_windows import select, summarize


class Isolation(unittest.TestCase):
    def setUp(self):
        self.pairs = {("A.a", "X#m"), ("B.b", "Y#n"), ("A.a", "X#z")}
        self.report = dict(
            missing=list(self.pairs),
            deferred=[("A.a", "X#m")],
            different=[("A.a", "X#m"), ("B.b", "Y#n")],
        )
        self.selection = select(self.report, self.pairs)
        self.attempt = {"A.a": ({"X#m"}, True), "B.b": (set(), False)}

    def test_plan(self):
        self.assertEqual(self.selection, {"A.a": {"X#m"}, "B.b": {"Y#n"}})
        result = summarize(self.selection, [self.attempt] * 2)
        self.assertEqual(
            result,
            dict(captured=["A.a"], tests=2, matched=[("A.a", "X#m")], unseen=[("B.b", "Y#n")]),
        )

    def test_bad_plan(self):
        for bad in [
            dict(missing=[]),
            dict(deferred=[("A.a", "X#x")]),
            dict(different=self.report["different"] * 2),
            dict(deferred=[], different=[]),
        ]:
            with self.assertRaises(ValueError):
                select(self.report | bad, self.pairs)

    def test_bad_results(self):
        for bad in [
            {},
            {"A.a": (set(), True)},
            self.attempt | {"A.a": (set(), True)},
            self.attempt | {"B.b": (set(), True)},
            self.attempt | {"A.a": ({"X#z"}, False)},
        ]:
            with self.assertRaises(ValueError):
                summarize(self.selection, [self.attempt, bad])


if __name__ == "__main__":
    unittest.main()
