"""Do not treat a hit in a different test as proof of a particular invocation."""

from copy import deepcopy
import unittest

from method_windows import observe


class Windows(unittest.TestCase):
    def setUp(self):
        self.key = "Example#method()V"
        self.other = "Example#other()V"
        self.targets = {k: dict(component="Example", calls=[n]) for n,k in
                        [("A.a", self.key), ("B.b", self.other)]}
        self.first = {"A.a": [self.key, self.other], "B.b": []}

    def test_separate(self):
        report = observe(self.targets, [self.first, self.first])
        self.assertEqual(report["withMatch"], 1)
        self.assertEqual(report["missing"], [("B.b", self.other)])
        self.assertEqual(report["matches"][self.other], [])

    def test_order(self):
        second = {"A.a": [], "B.b": [self.other]}
        report = observe(self.targets, [self.first, second])
        self.assertEqual(report["withMatch"], 0)
        self.assertEqual(report["different"], report["missing"])

    def test_damage(self):
        for damage in [
            lambda d: d.pop("B.b"),
            lambda d: d.update(unexpected=[]),
            lambda d: d["A.a"].append(self.other),
            lambda d: d["A.a"].reverse(),
            lambda d: d.update({"B.b": ["Unknown#other()V"]}),
        ]:
            bad = deepcopy(self.first)
            damage(bad)
            with self.assertRaises(ValueError):
                observe(self.targets, [self.first, bad])


if __name__ == "__main__":
    unittest.main()
