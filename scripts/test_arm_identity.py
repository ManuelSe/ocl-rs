"""Controls for repeated-ligand identity, permutation and observation parsing."""

from collections import Counter
import unittest
import arm_identity as a


class Arms(unittest.TestCase):
    def test_permutation(self):
        for n in (2, 3):
            ids = set()
            symmetric = set()
            for k in a.configurations(n):
                target = a.identity(k)
                self.assertEqual(target, a.identity((1 - k[0], k[2], k[1], k[3], k[4])))
                self.assertEqual(target, a.identity((k[0], k[2], k[3], k[1], k[4])))
                self.assertEqual(len(set(k[1:])) == 4, target != a.identity((k[0] ^ 1, *k[1:])))
                self.assertEqual(k, a.reflection(a.reflection(k, n), n))
                ids.add(target)
                if target == a.identity(a.reflection(k, n)):
                    symmetric.add(target)
            self.assertEqual(len(ids), 36 if n == 2 else 400)
            self.assertEqual(len(symmetric), 2 if n == 2 else 4)

    def test_record(self):
        key = (0, 0, 0, 0, 0)
        atoms, edges, _ = a.graph(2)
        ordinary = "0-0"
        active = "1-0"
        flags = ordinary + (active + ordinary + active + ordinary * 2) * 4
        parity = "0" + "20200" * 4
        rec = [atoms, edges, parity, flags, str(0x40000)]

        def check(row, order):
            errors = Counter()
            a.classify(key, 2, row, order, errors, "")
            return dict(errors)

        base = list(range(21))
        self.assertFalse(check(rec, base))
        for i, value, expected in [
            (2, "1" + parity[1:], "root"),
            (2, parity.replace("2", "1"), "arm"),
            (3, flags.replace("1-0", "1-1"), "stereoFlags"),
            (4, str(0x20000), "chirality"),
        ]:
            trial = rec.copy()
            trial[i] = value
            self.assertEqual(check(trial, base), {expected: 1})
        changed = base.copy()
        changed[2], changed[3] = changed[3], changed[2]
        self.assertEqual(check(rec, changed), {"arm": 1})
        rec[2] = parity.replace("2", "1", 1)
        self.assertFalse(check(rec, changed))
        with self.assertRaises(ValueError):
            check(rec, base[:-1] + [1])
        with self.assertRaises(ValueError):
            check([atoms, edges + "x", *rec[2:]], base)


if __name__ == "__main__":
    unittest.main()
