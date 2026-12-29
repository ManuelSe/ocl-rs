"""Reject missing, duplicated or incorrectly attributed child observations."""

import unittest
from child_sessions import compare


class ChildTest(unittest.TestCase):
    def setUp(self):
        self.calls = {"ExampleTest$A": ["Lib#a()V", "Lib#b()V"]}
        self.names = ["ExampleTest.first", "ExampleTest.second"]
        self.data = {
            (n, o): [dict(owner="ExampleTest$A", test=self.names[i], hits=["Lib#a()V"])]
            for n in (1, 2)
            for i, o in enumerate(("forward", "reverse"))
        }

    def analyze(self):
        return compare(self.data, self.calls, self.names, {"Lib#b()V"})

    def test_cache(self):
        result = self.analyze()
        for mode in result.values():
            self.assertNotEqual(
                mode["forward"]["launches"], mode["reverse"]["launches"]
            )
            for order in mode.values():
                self.assertEqual(order["missing"], [("ExampleTest$A", "Lib#b()V")])
                self.assertEqual(order["childOnly"], ["Lib#a()V"])

    def test_damage(self):
        for edit in (
            lambda items: self.data.pop((2, "forward")),
            lambda items: items.clear(),
            lambda items: items.extend(items.copy()),
            lambda items: items[0].update(test="AnotherTest.first"),
            lambda items: items[0].update(owner="ExampleTest$B"),
            lambda items: items[0].update(hits=[]),
            lambda items: items[0]["hits"].append("Lib#a()V"),
            lambda items: self.calls.update({"ExampleTest$B": []}),
        ):
            self.setUp()
            edit(self.data[(1, "forward")])
            with self.assertRaises(ValueError):
                self.analyze()


if __name__ == "__main__":
    unittest.main()
