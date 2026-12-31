"""Independent small counts and damaged identity outputs."""

import unittest
from tempfile import TemporaryDirectory

import labelled_trees as study


class LabelledTrees(unittest.TestCase):
    def test_rooted_counts(self):
        roots, marked = study.expected(4)
        # In butyl order, n-, sec-, iso- and tert- allow 4, 4, 3 and 2 sites.
        self.assertEqual([0, 1, 1, 2, 4], roots)
        self.assertEqual([0, 1, 2, 5, 13], marked)
        _, labels = study.encode("(()()())")
        self.assertEqual(2, len(set(labels)))
        self.assertEqual(1, len(set(labels[1:])))
        self.assertNotEqual(labels[0], labels[1])
        self.assertEqual(4, len(set(study.encode("(((())))")[1])))

    def test_invalid_tree(self):
        for tree in ("", "()()", "(()()()())", "(()", "())"):
            with self.subTest(tree=tree), self.assertRaises(ValueError):
                study.encode(tree)

    def test_equivalence(self):
        with TemporaryDirectory() as tmp:
            path = study.Path(tmp)
            source, capture = path / "sample", path / "output"
            source.write_text("3,0,0\tXC)C)),CC)X)),CC)X))\n")
            data = [
                f"3\t{atom}\t{charge}\t{word}\t{atom}/{charge}/{kind}\n"
                for atom, ion in ((8, -1), (7, 1))
                for word, kind in (("XC)C))", "center"), ("CC)X))", "end"), ("CC)X))", "end"))
                for charge in (0, ion)
            ]

            def evaluate(rows):
                capture.write_text("".join(rows))
                return study.validate(3, source, capture, 2)

            self.assertEqual({"rows": 12, "distinct": 8, "multiplicities": {1: 4, 2: 4}}, evaluate(data))
            for bad in (data[:-1], data + [data[0]], data[::-1]):
                with self.assertRaises(ValueError):
                    evaluate(bad)
            for i, wrong, reason in [
                (4, "8/0/other", "split orbit"), (2, "8/0/center", "collision"),
                (1, "8/0/center", "collision"), (6, "8/0/center", "collision"),
            ]:
                changed = data.copy()
                changed[i] = data[i].rsplit("\t", 1)[0] + "\t" + wrong + "\n"
                with self.subTest(row=i), self.assertRaisesRegex(ValueError, reason):
                    evaluate(changed)


if __name__ == "__main__":
    unittest.main()
