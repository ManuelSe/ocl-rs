"""Controls for losing an alternative, joining identities and missing a frame."""

import unittest
import outside_groups as g


class OutsidePanel(unittest.TestCase):
    def setUp(self):
        self.rows = []
        for n, mask, t, w, m in g.designs():
            sign = w.bit_count() % 2
            self.rows.append(
                f"{n} {mask} {t} {w} {m} {150 if sign else 105} true K{n}-{mask}-{t}-{sign}"
            )

    def test_complete(self):
        x = g.audit(self.rows)
        self.assertEqual((x["rows"], x["ids"], x["classes"]), (5632, 88, 88))
        for k in ("joins", "splits", "wrong", "unstable"):
            self.assertEqual(x[k], 0)

    def test_loss(self):
        self.rows[0] = self.rows[0].replace("105 true", "104 false")
        x = g.audit(self.rows)
        self.assertEqual((x["wrong"], x["unstable"]), (1, 1))

    def test_merge(self):
        self.rows[0] = self.rows[0][:-1] + "1"
        x = g.audit(self.rows)
        self.assertEqual((x["joins"], x["splits"]), (1, 1))

    def test_layout(self):
        for rows in (self.rows[:-1], self.rows + [""], [self.rows[1], *self.rows[1:]]):
            with self.assertRaises(ValueError):
                g.audit(rows)


if __name__ == "__main__":
    unittest.main()
