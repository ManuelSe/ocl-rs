"""Negative controls for the four-ligand grant comparison."""

import unittest
from grant_four import lexical, sites, orient
from four_check import check_role


class Four(unittest.TestCase):
    def test_positions(self):
        for mark in ("1", "%12"):
            suffix = f"([Cl:2])[NH:3][CH2:6][O:4]{mark}"
            for text, p in [
                (f"[C@:5]{mark}([F:1])" + suffix, 1),
                (f"[F:1][C@:5]{mark}" + suffix, 2),
                (f"[O:4]{mark}[CH2:6][NH:3][C@:5]{mark}([Cl:2])[F:1]", 1),
            ]:
                self.assertEqual(sites(*lexical(text)), {5: [[1, 2, 3, 4], p, 0]})
                self.assertEqual(
                    sites(*lexical(text.replace("@", "@@"))), {5: [[1, 2, 3, 4], 3 - p, 0]}
                )

    def test_constitution(self):
        text = "[F:1][C@:5]([Cl:2])([CH2:3][CH3:6])[CH2:4][CH3:7]"
        self.assertEqual(sites(*lexical(text)), {})
        self.assertEqual(sites(*lexical(text.replace("CH3:6", "OH:6"))), {5: [[1, 2, 3, 4], 2, 1]})
        self.assertEqual(sites(*lexical(text.replace("[Cl:2]", "Cl"))), {})
        self.assertEqual(sites(*lexical("[F:1][C@H:5]([Cl:2])[Br:3]")), {})
        with self.assertRaises(ValueError):
            orient([1, 2, 2, 4], 1)

    def test_damage(self):
        ref = dict(
            atoms=[[1, "F"], [2, "Cl"], [3, "Br"], [4, "I"], [5, "C"]],
            sites=[[5, [1, 2, 3, 4], 2, 1, 0]],
        )
        role = "1:F,2:Cl,3:Br,4:I,5:C:"
        for field, verdict in [
            ("2:0:1:2:3:4", "match"),
            ("1:0:1:2:4:3", "match"),
            ("1:0:1:2:3:4", "opposite"),
            ("0:0:1:2:3:4", "missing0"),
            ("2:1:1:2:3:4", "neighbours"),
            ("2:0:1:2:3:3", "neighbours"),
        ]:
            self.assertEqual(check_role(role + field, ref, 0), [(verdict, 5)])
        self.assertEqual(check_role(role + "2:0:1:2:3:4", ref, 1), [("opposite", 5)])
        self.assertEqual(
            check_role(role.replace("F", "O") + "2:0:1:2:3:4", ref, 0), [("labels", 0)]
        )


if __name__ == "__main__":
    unittest.main()
