"""Independent examples and rejected changes for the NCI development panel."""

import unittest

from nci_round_trip import inspect, rings, trace


def exchange(first, size):
    result = []
    for k in range(size):
        u = first + k
        v = first + (k + 1) % size
        result.append((min(u, v), max(u, v), 1 + k % 2, 2 - k % 2, 1))
    return result


class NciRoundTripTest(unittest.TestCase):
    def test_written_graph(self):
        self.assertEqual(trace("ClC(=O)N"), ([(17, 0), (6, 0), (8, 0), (7, 0)],
                                            [(0, 1, 1), (1, 2, 2), (1, 3, 1)]))
        self.assertEqual(trace("[Zn++].[O-].[Al+3].[NH3+]"),
                         ([(30, 2), (8, -1), (13, 3), (7, 1)], []))
        self.assertEqual(trace("N#CBr"), ([(7, 0), (6, 0), (35, 0)], [(0, 1, 3), (1, 2, 1)]))
        for text in ("C=1CC1", "C1CC=1", "C%10CC=%10"):
            self.assertEqual(trace(text), ([(6, 0)] * 3, [(0, 1, 1), (0, 2, 2), (1, 2, 1)]))

    def test_invalid_input(self):
        for text in ("", ")", "(C)", "1CC1", "c1ccccc1", "C=1CC-1", "C1CC", "C(C", "C=-O", "[13C]"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                trace(text)

    def test_disjoint_cycles(self):
        six, ten = exchange(0, 6), exchange(6, 10)
        self.assertEqual(rings(16, six + [(1, 8, 1, 1, 0)] + ten), {6: 1, 10: 1})
        self.assertEqual(rings(16, [(i, j, b, a, 1) for i, j, a, b, _ in ten]), {10: 1})

    def test_invalid_exchange(self):
        tail = exchange(0, 6)[1:]
        for edge in ((0, 1, 1, 2, 0), (0, 1, 2, 1, 1), (0, 1, 2, 3, 1),
                     (0, 1, 1, 1, 1), (0, 6, 1, 2, 1), tail[0]):
            with self.subTest(edge=edge), self.assertRaises(ValueError):
                rings(6, [edge] + tail)

    def test_record(self):
        row = "5 code 6:0 6:0 8:0 | 0:1:1:1:0 1:2:2:2:0"
        self.assertEqual(inspect("CC=O", "5", "code", row), (3, 2, {}))
        for old, new in (("5", "4"), ("code", "x"), ("8:0", "8:-1"), ("8:0", "7:0"),
                         ("1:2:2", "0:2:2"), ("2:2:0", "1:1:0"), ("2:2:0", "2:1:0")):
            with self.subTest(old=old), self.assertRaises(ValueError):
                inspect("CC=O", "5", "code", row.replace(old, new))


if __name__ == "__main__":
    unittest.main()
