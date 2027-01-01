"""Synthetic controls for pairing replicated line-search experiments."""

from unittest import TestCase, main
from line_dock_compare import conditions, effect, label, paired


class Dock(TestCase):
    def test_schedule(self):
        jobs = list(conditions())
        self.assertEqual(512, len(set(map(label, jobs))))
        self.assertEqual(128, len(set(j[:-2] for j in jobs)))
        self.assertEqual(32, len(set(j[1:-2] for j in jobs)))

    def test_changes(self):
        a = [[-2, 2.0, 1.1], [-1, 0.9, 0.7]]
        b = [[-4, 2.7, 2.01], [-2, 0.6, 0.3]]
        x = effect(a, b)
        self.assertTrue(x["lost"] and x["strictLost"])
        self.assertTrue(effect(b, a)["gained"] and effect(b, a)["strictGained"])
        self.assertEqual(-2, x["firstScore"])
        self.assertAlmostEqual(-0.4, x["bestResonance"])
        self.assertEqual("farther", x["direction"])
        self.assertEqual("closer", effect(b, a)["direction"])
        self.assertEqual("same", effect(a, [[0, 2, 1.1 + 1.0e-13]])["direction"])

    def test_different_topologies(self):
        a = [[-3, 2.1, 1.0]]
        b = [[-2, 1.9, 1.2]]
        row = effect(a, b)
        self.assertTrue(row["strictGained"])
        self.assertFalse(row["gained"])
        self.assertEqual("farther", row["direction"])

    def test_pairing(self):
        poses = {k + "-default-cif-0-CHEMPLP-12": [[0, 0.1, 0.1]] for k in ("parent", "fixed")}
        traces = {n: "x" for n in poses}
        receptors = {"parent-default-cif": "one", "fixed-default-cif": "two"}
        with self.assertRaisesRegex(ValueError, "receptor changed"):
            paired(poses, traces, receptors)
        receptors["fixed-default-cif"] = "one"
        delta, group = paired(poses, traces, receptors)
        self.assertEqual(1, len(delta))
        self.assertEqual(0, group["parent-fixed-CHEMPLP-12"]["changed"])
        self.assertEqual(1, group["parent-fixed-CHEMPLP-12"]["same"])


if __name__ == "__main__":
    main()
