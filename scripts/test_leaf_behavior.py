"""Negative controls for the MMFF and prediction detail comparator."""

from collections import Counter
import unittest

from leaf_behavior import MAX, MIN, differences, list_cases, methods, periods


class LeafControls(unittest.TestCase):
    def test_capture(self):
        cases = [("row 30", "3 40"), ("row 31", "3 4")]
        one, two = b"row 30\t3 40\n", b"row 31\t3 4\n"
        self.assertEqual(differences(cases, one + two), [])
        self.assertEqual(differences(cases, one + b"row 31\t3 40\n"), [1])
        for damage in [one, one + one, two + one, one + two + two, one + b"row 31\t\n",
                       one + b"row 31\t3 4\textra\n", one + b"row 31\n"]:
            with self.subTest(damage=damage), self.assertRaises(ValueError):
                differences(cases, damage)

    def test_period_schedule(self):
        rows = list(periods())
        self.assertEqual(len(rows), 122)
        self.assertEqual({z for z, _, _ in rows}, {MIN, MAX, *range(-1, 119)})
        self.assertEqual([z for z, _, hl in rows if hl >= 10],
                         [*range(21, 31), *range(39, 49)])
        self.assertEqual(sum(map(len, methods().values())), 12)

    def test_utf16_schedule(self):
        units = Counter()
        for case, _ in list_cases():
            fields = case.split()
            if fields[0] == "add" and len(fields[3]) > 1024:
                encoded = fields[3][1:]
                self.assertEqual(len(encoded), 4096)
                units.update(int(encoded[i:i+4], 16) for i in range(0, len(encoded), 4))
        self.assertEqual(units, Counter(range(65536)))


if __name__ == "__main__":
    unittest.main()
