"""Synthetic geometric and statistical controls independent of collected poses."""

from collections import Counter
from itertools import combinations
import unittest

from handed_angles import angle
import handed_capture as h
import handed_conformers as c


def make(index=0, slot=1, flip=False, end=False, anti=False):
    name = tuple(h.cases)[index]
    tag = f"{slot} 1 {name}"
    if end:
        return tag + " exhausted"
    sign = -1 if (index >= 2) != flip else 1
    # methyl along y, chlorine along z, methylene along x
    coordinates = [
        (6, 0, 1, 0),
        (6, 0, 0, 0),
        (17, 0, 0, sign),
        (6, 1.5, 0, 0),
        (6, 1.5, 0, -sign) if anti else (6, 1.5, -1, 0),
    ]
    order = (0, 1, 2, 3, 4) if index % 2 == 0 else (4, 3, 1, 2, 0)
    words = [str(x) for i in order for x in coordinates[i]]
    edges = {(0, 1), (1, 2), (1, 3), (3, 4)}
    graph = [str(int(tuple(sorted(edge)) in edges)) for edge in combinations(order, 2)]
    return " ".join([tag, *words, *graph])


class Handedness(unittest.TestCase):
    def test_normals(self):
        a, b, c = (0, 1, 0), (0, 0, 0), (1, 0, 0)
        for sign in (-1, 1):
            d = (1, 0, sign)
            self.assertEqual(angle(a, b, c, d), sign * 90)
            self.assertEqual(angle(d, c, b, a), sign * 90)
        self.assertEqual(abs(angle(a, b, c, (1, -1, 0))), 180)
        with self.assertRaises(ValueError):
            angle(a, b, c, (2, 0, 0))

    def test_oriented(self):
        for index in range(4):
            for anti, label in [(False, "P"), (True, "A")]:
                self.assertEqual(
                    c.frame(make(index, anti=anti), 1, index, 1), (label, 1)
                )
            with self.assertRaisesRegex(ValueError, "inverted"):
                c.frame(make(index, flip=True), 1, index, 1)

    def test_corruption(self):
        for field, value in [
            (0, "2"),
            (1, "9"),
            (2, "CCC"),
            (3, "7"),
            (5, "nan"),
            (5, "0"),
            (23, "0"),
            (24, "1"),
        ]:
            words = make().split()
            words[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                c.frame(" ".join(words), 1, 0, 1)

    def test_exhaustion(self):
        line = [make(slot=i, end=i > 1) for i in (1, 2, 3)]
        self.assertEqual(c.stream(iter(line), 1, 0), ("P--", 1))
        for bad in (line[:-1], [make(end=True), *line[1:]], [*line[:2], make(slot=3)]):
            with self.assertRaises(ValueError):
                c.stream(iter(bad), 1, 0)

    def test_contrasts(self):
        base = Counter({"PNA": h.N})
        self.assertTrue(c.compare([base] * 4, 1)["passed"])
        for i in range(4):
            for bad in ("NNA", "PAA", "PN-"):
                counts = [base] * 4
                counts[i] = Counter({bad: h.N})
                result = c.compare(counts, 1)
                self.assertFalse(result["passed"])
                self.assertEqual(sum(not row["passed"] for row in result["tests"]), 4)
        with self.assertRaises(ValueError):
            c.compare([base] * 3 + [Counter()], 1)


if __name__ == "__main__":
    unittest.main()
