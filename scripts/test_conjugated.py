"""Direction edits must invert exactly two neighboring bonds."""

import unittest
from itertools import product
from conjugated import marked, variants, scan
from conjugated_compare import check


class SharedTests(unittest.TestCase):
    def test_chain(self):
        for signs in product("/\\", repeat=4):
            s = "[F:1]{}[CH:2]=[CH:3]{}[CH:4]=[CH:5]{}[CH:6]=[CH:7]{}[Cl:8]".format(*signs)
            nodes = scan(s)
            sites, marks = marked(s, nodes)
            keys = [(2, 3), (4, 5), (6, 7)]
            self.assertEqual(sorted(sites), keys)
            edits = list(variants(s, nodes, marks, keys))
            self.assertEqual([x[2] for x in edits], [keys[:2], keys[1:]])
            for j, (_, text, targets) in enumerate(edits):
                updated, _ = marked(text, scan(text))
                for i, k in enumerate(keys):
                    want = 1 if signs[i] == signs[i + 1] else 2
                    self.assertEqual(sites[k][1], want)
                    self.assertEqual(updated[k][1], 3 - want if i in (j, j + 1) else want)

    def test_redundant(self):
        s = "[F:1]/[CH:2]=[C:3](/[Br:7])\\[CH:4]=[CH:5]/[Cl:6]"
        nodes = scan(s)
        sites, marks = marked(s, nodes)
        self.assertEqual(len(sites), 2)
        self.assertEqual(list(variants(s, nodes, marks, sites)), [])

    def test_wrong_role(self):
        row = dict(
            case=1,
            role=0,
            hit=[[2, 3], [4, 5]],
            sites=[[[2, 3], [[0, 1], [0, 4]], 1, 1], [[4, 5], [[0, 3], [0, 6]], 1, 1]],
        )

        def field(a, b):
            return f"2:3:1:0:4:0:{a};4:5:3:0:6:0:{b}"

        for left, right, misses in [
            (field(2, 2), field(1, 1), 0),
            (field(1, 2), field(1, 1), 10),
            (field(1, 1), field(2, 2), 40),
            ("!bad", field(1, 1), 20),
        ]:
            raw = "\t".join(["1"] + [left, right] * 10)
            self.assertEqual(len(check([(row, None)], [raw])["failures"]), misses)


if __name__ == "__main__":
    unittest.main()
