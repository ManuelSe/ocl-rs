"""Small controls for the frozen patent methine experiment."""

from itertools import permutations
import unittest

from grant_stereo import Exclude, scan, sites, sort_parity
from grant_compare import check_role
from grant_order import trace


class TestMethine(unittest.TestCase):
    def test_six_orders(self):
        for p, order in enumerate(permutations([1, 2, 3])):
            for mark, base in (("@", 2), ("@@", 1)):
                a, b, c = (["", "[F:1]", "[Cl:2]", "[Br:3]"][k] for k in order)
                expected = 3 - base if p in (1, 2, 5) else base
                self.assertEqual(
                    sites(scan(f"{a}[C{mark}H:4]({b}){c}")), {4: [[1, 2, 3], expected, 3]}
                )
                self.assertEqual(sort_parity(order, base), expected)

    def test_domain(self):
        for text in [
            "[C@H:1]([F:2])([Br:3])[Cl:4]",
            "[F:1][C@H:2]1[O:3]CC[NH:4]1",
            "[F:1][C@H:2]([CH3:3])[CH3:4]",
            "[F:1][C@H:2](O)[Cl:3]",
        ]:
            self.assertFalse(sites(scan(text)))
        for text in ("C1CC", "C(", "C)", "C*", "C%12CC"):
            with self.assertRaises(Exclude):
                scan(text)

    def test_second_shell(self):
        src = "[OH:2][C@H:1]([CH3:3])[CH2:4]C"
        self.assertEqual(sites(scan(src)), {1: [[2, 3, 4], 2, 2]})
        self.assertEqual(sites(scan(src.replace("[CH3:3]", "[CH2:3]C"))), {})

    def test_local(self):
        e = dict(atoms=[[1, "C"], [2, "F"], [3, "O"], [4, "N"]], sites=[[1, [2, 3, 4], 1, 2, 3]])
        for tag, result in [
            ("1:1:2:3:4", "match"),
            ("2:1:3:2:4", "match"),
            ("1:1:3:2:4", "opposite"),
            ("0:1:2:3:4", "missing0"),
            ("1:1:2:3:5", "neighbours"),
            ("1:2:2:3:4", "neighbours"),
        ]:
            role = "1:C:" + tag + ",2:F,3:O,4:N"
            self.assertEqual(check_role(role, e, 0), [(result, 1)])
        self.assertEqual(check_role(role.replace("2:F", "2:B"), e, 0), [("labels", 0)])

    def test_transport(self):
        def row(tag):
            return ["7\tx\ty\t1:C:" + tag + "\ty\tx\ty\n"]

        before = row("1:1:2:3:4")
        self.assertEqual(trace(before, row("2:1:3:2:4")), dict(records=1, flipped=1))
        for bad in ("1:1:3:2:4", "2:1:3:2:5", "2:0:3:2:4"):
            with self.assertRaises(ValueError):
                trace(before, row(bad))


if __name__ == "__main__":
    unittest.main()
