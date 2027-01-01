"""Small assignment controls without Java or a graph library."""

from itertools import combinations, permutations
from unittest import TestCase, main

from ion_paths import maximum, row


def explicit(n, m, mask):
    for size in range(min(n, m), 0, -1):
        for sources in combinations(range(n), size):
            for targets in permutations(range(m), size):
                if not any(
                    mask & (1 << (r * m + p)) for r, p in zip(sources, targets, strict=True)
                ):
                    return size
    return 0


class Ions(TestCase):
    def test_independent_bound(self):
        for n in range(1, 4):
            for m in range(1, 4):
                for veto in range(1 << (n * m)):
                    self.assertEqual(explicit(n, m, veto), maximum(n, m, veto))

    def test_preserve_distinct_allowed_pairs(self):
        self.assertEqual(2, row("2 2 8 3 1234 4321", 2, 2, 8))
        self.assertEqual(1, row("2 2 8 2 1230 3021", 2, 2, 8))
        self.assertEqual(0, row("2 2 15 1 1200 21", 2, 2, 15))
        for defect in (
            "2 2 8 3 1234 3421",  # vetoed
            "2 2 8 3 1234 4331",  # prior pair changed
            "2 2 8 3 1234 3321",  # repeated
            "2 2 8 2 1234 4321",  # count
            "2 2 7 3 1234 4321",  # wrong mask
        ):
            with self.assertRaises(ValueError):
                row(defect, 2, 2, 8)


if __name__ == "__main__":
    main()
