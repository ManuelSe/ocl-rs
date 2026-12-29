"""Controls for combining JUnit windows, child observations and program runs."""

import unittest

from method_panel import integrate, PROTOCOLS


class Panel(unittest.TestCase):
    def setUp(self):
        self.key = "T#run()V"
        self.targets = {self.key:dict(calls=["T.test", *PROTOCOLS], component="test")}
        self.groups = {0:{("T.test",self.key)}}
        self.results = {0:([{"T.test":[self.key]},{"T.test":[]}], [{"T.test"},set()])}
        self.programs = {name:[[self.key],[self.key]] for name in PROTOCOLS}

    def combined(self):
        return integrate(self.targets, self.groups, self.results, self.programs)

    def test_order_effects(self):
        report = self.combined()
        self.assertEqual(report["matching"], 2)
        self.assertEqual(report["different"], [("T.test",self.key)])
        self.assertEqual(report["differentForks"], ["T.test"])
        self.assertEqual(report["matches"][self.key], sorted(PROTOCOLS))

    def test_bad_windows(self):
        for damage in [
            lambda: self.results.clear(),
            lambda: self.groups.clear(),
            lambda: self.results[0][1][0].add("B.b"),
            lambda: self.results[0][1].pop(),
            lambda: self.results[0][0][1].clear(),
            lambda: self.programs.pop(PROTOCOLS[0]),
            lambda: self.programs[PROTOCOLS[1]].pop(),
            lambda: self.programs[PROTOCOLS[0]][0].clear(),
        ]:
            self.setUp()
            damage()
            with self.assertRaises(ValueError):
                self.combined()


if __name__ == "__main__":
    unittest.main()
