"""Check weighted family overlap and grant provenance with synthetic records."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import grant_overlap as g


class Exposure(unittest.TestCase):
    def test_weights(self):
        reserved = Counter(a=4, b=2, c=5, d=1, e=1)
        result = g.strata(reserved, {"a", "b", "z"}, {"a", "c", "z"})
        self.assertEqual(
            result,
            dict(
                previousOnly=dict(rows=2, families=1),
                grantOnly=dict(rows=5, families=1),
                both=dict(rows=4, families=1),
                neither=dict(rows=2, families=2),
            ),
        )

    def test_maps(self):
        self.assertEqual(g.key("[CH3:1][Cl:2]"), g.key("[Cl:8][CH3:7]"))
        self.assertNotEqual(g.key("[CH3:1][Cl:2]"), g.key("[CH3:1][Br:2]"))
        self.assertEqual(g.key("CCC"), g.key("C1CC1"))

    def test_rows(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "source"
            p.write_text("header\nC>>C\tX\nN>>N\tY\n")
            with patch.object(g, "SOURCE", g.fingerprint(p)):
                g.check_source({2: "N>>N"}, p)
                for wrong in [{1: "N>>N"}, {3: "C>>C"}]:
                    with self.assertRaises(ValueError):
                        g.check_source(wrong, p)
                p.write_text("header\nC>>C\tX\n")
                with self.assertRaises(ValueError):
                    g.check_source({1: "C>>C"}, p)


if __name__ == "__main__":
    unittest.main()
