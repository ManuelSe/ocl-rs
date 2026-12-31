"""Verify merge, observation and order failures on synthetic inputs."""

import copy
from io import StringIO
import json
import unittest

from grant_transit import STAGES, check
from grant_union import combine
from grant_ring_order import resolve


class Transit(unittest.TestCase):
    row = dict(
        row=19,
        group="a",
        atoms=[[1, "C"], [2, "O"], [3, "N"], [4, "F"]],
        sites=[[1, [2, 3, 4], 1, 2, 3]],
    )

    def test_join(self):
        a = ("a", self.row)
        b = copy.deepcopy(self.row)
        b["sites"][0][0] = 2
        self.assertEqual(len(combine(a, ("a", b))[1]["sites"]), 2)
        with self.assertRaisesRegex(ValueError, "shared site"):
            combine(a, a)
        with self.assertRaisesRegex(ValueError, "strings"):
            combine(a, ("b", b))
        b["group"] = "c"
        with self.assertRaisesRegex(ValueError, "maps"):
            combine(a, ("a", b))

    def test_phases(self):
        role = "1:C:1:1:2:3:4,2:O,3:N,4:F"
        opposite = "1:C:1:1:3:2:4,2:O,3:N,4:F"
        values = [role, opposite] * 8

        def counts(items):
            e = StringIO()
            rows, c = check(["19\t" + "\t".join(items)], [json.dumps(self.row)], e)
            self.assertEqual(rows, 1)
            return c

        self.assertEqual(len(counts(values)), 16)
        for i, stage in enumerate(STAGES):
            for bad, cause in [
                (opposite, "opposite"),
                (role.replace("1:C:1", "1:C:0"), "missing0"),
                (role.replace(":4,", ":5,"), "neighbours"),
                (role.replace("4:F", "4:I"), "labels"),
                ("!IOException", "!IOException"),
            ]:
                changed = values.copy()
                changed[2 * i] = bad
                self.assertEqual(counts(changed)[stage + "/reactants/" + cause], 1)
        with self.assertRaises(ValueError):
            counts(values[:-1])

    def test_resolution(self):
        a, b, c = "0:N:C", "0:C:C.C.O", "0:C:C.C.C"
        f = "23:C:1:1:0:0:0".split(":")
        expected = ([a, b, c], 2)
        self.assertEqual(resolve(f, ["1", a, c, b], expected)[4:], ["-1", "-3", "-2"])
        for trial in (["1", a, b, c], ["1", a, a, c], ["2", a, c, b]):
            with self.assertRaises(ValueError):
                resolve(f, trial, expected)


if __name__ == "__main__":
    unittest.main()
