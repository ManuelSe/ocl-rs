import tempfile
import unittest
from pathlib import Path

import fit_panel as panel


class PanelTest(unittest.TestCase):
    def test_oracles(self):
        lines = dict(panel.lines())
        self.assertEqual(243, len(lines))
        self.assertEqual(lines["line 0 0"], lines["line 80 0"])
        self.assertEqual(lines["line 1 1"], lines["line 1 -1"])
        self.assertEqual(lines["line 1 1"][1], panel.Q(41, 19))
        m = dict(panel.masks())
        self.assertEqual(720, len(m))
        for j in (0, 1, 2, 3):
            cov = m[f"mask 27 {1<<j} 0"][5:]
            self.assertEqual([i for i, x in enumerate(cov) if x], [5 * j])
            self.assertEqual(cov[5 * j], panel.Q(1, sum(x ** (2 * j) for x in range(-2, 3))))

    def test_defects(self):
        refs = [next(panel.lines()), next(panel.masks())]

        def row(k, v):
            return k + " " + " ".join(str(float(t)) for t in v) + "\n"

        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "capture"
            good = "".join(row(k, v) for k, v in refs)
            path.write_text(good)
            self.assertEqual(panel.compare(path, refs)["failures"], dict(line=0, mask=0))
            k, v = refs[1]
            path.write_text(row(*refs[0]) + row(k, v[:5] + list(reversed(v[5:]))))
            self.assertEqual(panel.compare(path, refs)["failures"], dict(line=0, mask=1))
            for bad in (
                "",
                good + good,
                good.replace("line 0 0", "line 1 0"),
                good.replace("0.8 ", "nan "),
                row(*refs[0]) + row(k, [1] + v[1:]),
            ):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    panel.compare(path, refs)


if __name__ == "__main__":
    unittest.main()
