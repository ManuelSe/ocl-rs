"""Synthetic checks for substituted alkene selection and parity normalization."""

from itertools import product
import unittest
from branched_grants import scan, sites, Exclude
from branched_compare import decode, verdict


def find(s):
    return sites(s, scan(s))


class BranchedTests(unittest.TestCase):
    def test_four_substituents(self):
        groups = ["[F:3]", "[Cl:4]", "[Br:5]", "[I:6]"]
        for left, right, first, last in product((0, 1), (2, 3), "/\\", "/\\"):
            # First written group and last written group are opposite for like marks.
            s = f"{groups[left]}{first}[C:1]({groups[left^1]})=[C:2]({groups[right^1]}){last}{groups[right]}"
            opposite = (first == last) ^ (left == 0) ^ (right == 2)
            self.assertEqual(find(s), {(1, 2): ([[3, 4], [5, 6]], 1 if opposite else 2)})

    def test_traversal(self):
        examples = [
            "[F:3]/[C:1]([Cl:4])=[CH:2]/[Br:5]",
            "[Br:5]/[CH:2]=[C:1]([Cl:4])/[F:3]",
            "[F:3][C:1](/[Cl:4])=[CH:2]/[Br:5]",
            "[F:3]/[C:1](/[Cl:4])=[CH:2]/[Br:5]",
        ]
        for s in examples:
            self.assertEqual(find(s), {(1, 2): ([[3, 4], [0, 5]], 2)})
        self.assertFalse(find(examples[0].replace("/", "", 1)))
        self.assertFalse(find(examples[0].replace("Cl", "F")))
        self.assertFalse(find(examples[0].replace(":4", "")))
        self.assertFalse(find(examples[-1].replace("(/", "(\\")))
        self.assertFalse(find("[CH2:3]1/[C:1]([Cl:4])=[CH:2]/[CH2:5]1"))
        with self.assertRaises(Exclude):
            find("[CH2:3]/1[C:1]([Cl:4])=[CH:2]/[CH2:5]1")

    def test_tie(self):
        s = "[CH3:4]/[C:1]([CH2:3][Cl:6])=[CH:2]/[F:5]"
        self.assertEqual(find(s), {(1, 2): ([[3, 4], [0, 5]], 1)})
        self.assertFalse(find(s.replace("[CH2:3][Cl:6]", "[CH3:3]")))

    def test_mutations(self):
        def score(t):
            return verdict(decode(t).get((1, 2)), [[3, 4], [0, 5]], 1)

        base = "1:2:4:3:5:0:1"
        self.assertEqual(score(base), "matched")
        self.assertEqual(score("1:2:3:4:5:0:2"), "matched")
        self.assertEqual(score("1:2:3:4:5:0:1"), "inverted")
        self.assertEqual(score("1:2:4:3:5:0:3"), "unspecified")
        self.assertEqual(score("1:2:4:3:6:0:1"), "substituents")
        self.assertEqual(score("!Unknown"), "missing")
        with self.assertRaises(ValueError):
            score(base + ";" + base)


if __name__ == "__main__":
    unittest.main()
