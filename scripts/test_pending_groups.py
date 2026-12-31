"""Count ID changes separately from changes of comparison flags."""

import unittest
from unittest.mock import patch
import pending_groups as p


class GroupControls(unittest.TestCase):
    def compare(self, left, right):
        with patch.object(p, "frames", return_value=[(5, 1, 1, -1), (5, 1, 30, -1)]):
            return p.audit(left, right, False)["group"]

    def test_join_class(self):
        x = self.compare(["5 1 1 -1 1 A", "5 1 30 -1 1 B"], ["5 1 1 -1 0 A", "5 1 30 -1 0 A"])
        self.assertEqual(x, dict(rows=2, changed=1, fixed=2, **{"splits-before": 1}))

    def test_new_mismatch(self):
        x = self.compare(["5 1 1 -1 0 A", "5 1 30 -1 0 A"], ["5 1 1 -1 1 B", "5 1 30 -1 1 A"])
        self.assertEqual(x["newFailures"], 2)
        self.assertEqual(x["changedPassing"], 1)
        self.assertEqual(x["splits-after"], 1)

    def test_invalid_rows(self):
        rows = ["5 1 1 -1 0 A", "5 1 30 -1 0 A"]
        for bad in [rows[:1], rows[::-1], rows + [rows[0]], ["5 1 1 -1 128 B", rows[1]]]:
            with self.assertRaises(ValueError):
                self.compare(rows, bad)

    def test_orbit(self):
        for n, ring in [(5, False), (6, True)]:
            signs = 31 if n == 5 else 63
            for w in range(signs + 1):
                reverse = signs ^ p.reflect(n, w, ring)
                self.assertEqual(w, signs ^ p.reflect(n, reverse, ring))
                for x in (reverse, w ^ signs):
                    self.assertEqual(p.classify(n, w, -1, ring), p.classify(n, x, -1, ring))

    def test_counts(self):
        self.assertEqual(sum(1 for _ in p.frames(False)), 16984)
        self.assertEqual(sum(1 for _ in p.frames(True)), 12744)


if __name__ == "__main__":
    unittest.main()
