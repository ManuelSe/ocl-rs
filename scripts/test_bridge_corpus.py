"""Independent orbit controls and corrupted bridge records."""

from io import StringIO
from itertools import permutations
import unittest

import bridge_corpus as b


class Bridges(unittest.TestCase):
    def test_group(self):
        hubs = "CN"
        arms = ["CCCO", "NNOO", "ONOC"]
        key = hubs + "".join(arms)
        explicit = {hubs + "".join(p) for p in permutations(arms)}
        explicit |= {hubs[::-1] + "".join(p[::-1] for p in perm) for perm in permutations(arms)}
        self.assertEqual(len(explicit), 12)
        self.assertEqual({b.orbit(x) for x in explicit}, {min(explicit)})
        # One path cannot be flipped while the two junctions stay put.
        other = hubs + arms[0][::-1] + "".join(arms[1:])
        self.assertNotEqual(b.orbit(key), b.orbit(other))
        self.assertEqual(b.cardinality(), 184251)

    def test_rows(self):
        one = "CN" + "C"*12
        two = "NC" + "C"*12
        three = "NN" + "C"*12
        keys = [one, two, three]
        raw = (one + "\t10" + "2"*12 + "\ta\n" +
               two + "\t01" + "2"*12 + "\ta\n" +
               three + "\t00" + "2"*12 + "\tb\n")
        self.assertEqual(b.compare(StringIO(raw), keys), {1: 1, 2: 1})
        for altered in (raw.replace("10", "00"), raw.replace("\tb", "\ta"),
                        raw.replace("\ta", "\tc", 1), raw.replace(two, one),
                        raw.replace("\tb", "\t"), raw + raw, raw[:-4]):
            with self.assertRaises(ValueError):
                b.compare(StringIO(altered), keys)


if __name__ == "__main__":
    unittest.main()
