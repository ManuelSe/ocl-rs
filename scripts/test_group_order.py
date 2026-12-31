"""Small hand-constructed controls for the group-order readers."""

import unittest
from group_order import chain, delta, meanings, read_panel, rings


class Readers(unittest.TestCase):
    def setUp(self):
        self.group = [(3, 1, 1, 2)]
        self.lines = [f"3 1 1 2 {w} 0 a" for w in range(8)]

    def test_sets(self):
        s = {meanings(8, 11, 164, w, False)[1] for w in range(256)}
        self.assertEqual(64, len(s))
        self.assertEqual({4}, set(map(len, s)))
        self.assertEqual({0, 4}, set(meanings(4, 11, 4, 0, True)[1]))
        self.assertTrue(meanings(4, 11, 4, 2, True)[0])
        self.assertFalse(meanings(4, 11, 4, 0, True)[0])

    def test_bad_order(self):
        with self.assertRaises(ValueError):
            list(read_panel(self.lines[::-1], self.group))
        with self.assertRaises(ValueError):
            chain(["1 1 a a a a"])

    def test_bad_size(self):
        for rows in (self.lines[:-1], self.lines + ["extra"]):
            with self.assertRaises(ValueError):
                list(read_panel(rows, self.group))

    def test_swap(self):
        self.lines[1] = "3 1 1 2 1 0 b"
        with self.assertRaisesRegex(ValueError, "inversion"):
            list(read_panel(self.lines, self.group))

    def test_join(self):
        with self.assertRaisesRegex(ValueError, "relation"):
            rings(self.lines, self.group)

    def test_drift(self):
        before = list(read_panel(self.lines, self.group))
        after = list(before)
        after[0] = (*before[0][:5], 16, "b")
        d = delta(before, after)
        self.assertEqual((1, 1), (d["changedPassingKeys"], d["newlyFailedChecks"]))
        with self.assertRaisesRegex(ValueError, "unmatched"):
            delta(before, after[:-1])


if __name__ == "__main__":
    unittest.main()
