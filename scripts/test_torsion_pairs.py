"""Small transport problems with independent exact assignment costs."""

from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from unittest import TestCase, main
from torsion_pairs import compare, controls, distance


class TorsionPairsTest(TestCase):
    def test_controls(self):
        controls()

    def test_assignment(self):
        for n in (3, 4, 5):
            triples = list(combinations_with_replacement(range(n), 3))
            for x, y, offset in product(triples, triples, (0, 1)):

                def cost(order):
                    return sum(
                        min((i + j + offset) % n, (-i - j - offset) % n)
                        for i, j in zip(x, order)
                    )

                best = min(map(cost, permutations(y)))
                a = [x.count(i) for i in range(n)]
                b = [y.count(i) for i in range(n)]
                self.assertEqual(distance(a, b, offset), Fraction(5 * best, 3))

    def test_matching(self):
        ids = ["a>", "a<", "b+", "b-", "c>", "d-"]
        bins = [[127] + [0] * (71 if k[-1] in "<>" else 35) for k in ids]
        result = compare(ids, bins)
        self.assertEqual(result[">"]["directOnly"], 1)
        self.assertEqual(result["+"]["inverseOnly"], 1)
        for kind in (">", "+"):
            self.assertEqual(result[kind]["integer"]["zero"], 1)
            self.assertEqual(result[kind]["half"]["median"], 5)
        for invalid in (ids[:-1], ids[:-1] + ["b+"], ids[::-1]):
            with self.assertRaises(ValueError):
                compare(invalid, bins)


if __name__ == "__main__":
    main()
