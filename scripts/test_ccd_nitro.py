"""Independent controls for CCD selection, traversal and charge accounting."""

from copy import deepcopy
import json
import unittest
from ccd_nitro import assess, select


def nitro():
    return dict(
        id="control",
        atoms=[[6, 0, 0], [7, 0, 1], [8, 0, 0], [8, 0, -1]],
        bonds=[[0, 1, 1], [1, 2, 2], [1, 3, 1]],
    )


def series():
    return [
        dict(id="control", mode=mode, success=True, orders=[2, 1], charges=[0, 1, 0, -1])
        for mode in range(8)
    ]


def measure(lines):
    return assess([select(nitro())], map(json.dumps, lines))


class ChargeControl(unittest.TestCase):
    def test_selection(self):
        self.assertEqual(select(nitro())["o"], [2, 3])
        for i, j, value in [(0, 0, 30), (0, 1, 13), (1, 2, None), (3, 2, 0)]:
            row = nitro()
            row["atoms"][i][j] = value
            self.assertIsNone(select(row))
        row = nitro()
        row["bonds"].append([0, 2, 1])
        self.assertIsNone(select(row))

    def test_resonance_and_extra_charge(self):
        rows = series()
        rows[4].update(orders=[1, 2], charges=[0, 1, -1, 0])
        self.assertEqual(measure(rows)["extraCharges"], 0)
        rows[4]["charges"][3] = -1
        rows[7]["charges"][2] = -1
        result = measure(rows)
        self.assertEqual(result["masks"], {"control": 9})
        self.assertEqual(result["affected"], 1)
        self.assertEqual(result["extraCharges"], 2)

    def test_reject(self):
        rows = series()
        for change in [
            dict(id="wrong"),
            dict(mode=5),
            dict(success=False),
            dict(orders=[1, 1]),
            dict(charges=[0, 1, 0, 0]),
            dict(charges=[0, 1, -1, -1]),
            dict(charges=[0, 0, 0, -1]),
            dict(charges=[1, 1, 0, -1]),
        ]:
            altered = deepcopy(rows)
            altered[0].update(change)
            with self.assertRaises(ValueError):
                measure(altered)
        with self.assertRaises(ValueError):
            measure(rows + [rows[0]])
        with self.assertRaises((StopIteration, ValueError)):
            measure(rows[:-1])


if __name__ == "__main__":
    unittest.main()
