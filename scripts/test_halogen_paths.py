"""Independent geometric and statistical controls for the paired path screen."""

from collections import Counter
from itertools import combinations
import unittest
from unittest.mock import patch

import halogen_capture as study
import halogen_paths as check


def fixture(index, slot=1, *, strategy=2, flip=False, end=False, terminal=-1):
    tag = f"{strategy} {slot} 7 {study.CASES[index]}"
    if end:
        return tag + " exhausted"
    # y, z and x form a positively oriented basis for the first configuration.
    sign = -1 if (index % 4 >= 2) != flip else 1
    points = [
        (6, 0, 1, 0), (6, 0, 0, 0), (9 if index < 4 else 35, 0, 0, sign),
        (6, 1.5, 0, 0), (6, 1.5, terminal, 0 if terminal else -sign),
    ]
    order = (4, 3, 1, 2, 0) if index % 2 else (0, 1, 2, 3, 4)
    edges = {(0, 1), (1, 2), (1, 3), (3, 4)}
    graph = [str(int(tuple(sorted(edge)) in edges)) for edge in combinations(order, 2)]
    return " ".join([tag, *(str(v) for i in order for v in points[i]), *graph])


class HalogenPaths(unittest.TestCase):
    def test_known_angles(self):
        for index in range(8):
            for method in (2, 4):
                for terminal, state in ((-1, "P"), (1, "N"), (0, "A")):
                    line = fixture(index, strategy=method, terminal=terminal)
                    self.assertEqual((state, 1.0), check.frame(line, 7, index, method, 1))
            with self.assertRaisesRegex(ValueError, "configuration"):
                check.frame(fixture(index, flip=True), 7, index, 2, 1)

    def test_damage(self):
        for i, v in ((0, "4"), (1, "2"), (2, "8"), (3, study.CASES[1]), (12, "35"),
                     (5, "NaN"), (6, "0"), (24, "2"), (25, "1"), (33, "0")):
            fields = fixture(0).split()
            fields[i] = v
            with self.subTest(field=i), self.assertRaises(ValueError):
                check.frame(" ".join(fields), 7, 0, 2, 1)
        with patch.object(check.handed_angles, "angle", return_value=-90):
            with self.assertRaisesRegex(ValueError, "sector disagreement"):
                check.frame(fixture(0), 7, 0, 2, 1)

    def test_exhaustion(self):
        rows = [fixture(0, n, end=n > 1) for n in range(1, 5)]
        self.assertEqual(("P---", 1.0), check.path(iter(rows), 7, 0, 2))
        for bad in (rows[:-1], [fixture(0, end=True), *rows[1:]], [*rows[:3], fixture(0, 4)]):
            with self.assertRaises(ValueError):
                check.path(iter(bad), 7, 0, 2)

    def test_order_only(self):
        # Each slot keeps its marginal distribution. Only the joint paths differ.
        n = study.N // 2
        data = {(i, s): Counter({"AA--": n, "PP--": n}) for i in range(8) for s in (2, 4)}
        balanced = check.compare(data, 1.0)
        self.assertFalse(balanced["failed"])
        self.assertGreater(balanced["power"], 0.99)
        data[7, 4] = Counter({"AP--": n, "PA--": n})
        shifted = check.compare(data, 1.0)
        self.assertEqual(0.5, shifted["largest"])
        self.assertEqual(
            {f"Br/adaptive/{pair}/path:{seq}" for pair in ("2-3", "1-3")
             for seq in ("AA--", "AP--", "PA--", "PP--")},
            set(shifted["failed"]),
        )

    def test_loss_and_invalid_sequence(self):
        for key, n in (("A---", study.N-1), ("----", study.N), ("A--N", study.N), ("AX--", study.N)):
            with self.assertRaises(ValueError):
                check.margins({key: n})


if __name__ == "__main__":
    unittest.main()
