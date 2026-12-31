"""Order controls for ring digits and the initial virtual hydrogen."""

import unittest

from grant_rings import lexical, sites, Exclude


class RingOrder(unittest.TestCase):
    def check(self, text, order, role, sign):
        nodes, tags = lexical(text)
        a = next(n for n in nodes if n["id"] == 4)
        self.assertEqual([nodes[j]["id"] for j, _ in a["bonds"]], order)
        self.assertEqual(tags[4], role)
        self.assertEqual(sites(nodes)[4], [[1, 2, 3], sign, 3])

    def test_opening(self):
        for number in ("1", "%12"):
            # F is previous, O at the opening digit, N next.
            text = f"[F:1][C@H:4]{number}[NH:3]C[O:2]{number}"
            self.check(text, [1, 2, 3], (1, 0, False), 2)
            self.check(text.replace("@", "@@"), [1, 2, 3], (1, 0, False), 1)

    def test_closing(self):
        self.check("[O:2]1C[NH:3][C@H:4]1[F:1]", [3, 2, 1], (0, 1, False), 1)

    def test_initial_h(self):
        self.check("[C@H:4]1([F:1])[NH:3]C[O:2]1", [2, 1, 3], (1, 0, True), 2)
        self.check("[C@H:4]([F:1])([O:2]C)[NH:3]C", [1, 2, 3], (0, 0, True), 1)

    def test_two_openings(self):
        self.check("[C@H:4]12[N:3](C[O:2]2)C[S:1]1", [1, 2, 3], (2, 0, True), 1)
        self.check("[C@H:4]21[N:3](C[O:2]2)C[S:1]1", [2, 1, 3], (2, 0, True), 2)

    def test_reuse(self):
        self.check("C1CC1.[F:1][C@H:4]1[NH:3]C[O:2]1", [1, 2, 3], (1, 0, False), 2)
        for s in ("[C@H:4]1C", "C1.C1", "C%1C", "C2(C"):
            with self.assertRaises(Exclude):
                lexical(s)


if __name__ == "__main__":
    unittest.main()
