"""Synthetic negative controls for the consecutive docking trajectory comparator."""

import math
import unittest

import pose_paths as p


def make_frame(state, points=None):
    if points is None:
        points = p.geometry(1, state)
    initial = [0.0] * 6 + [-math.pi / 3] * 2
    data = [p.SEEDS[0], 1, 1, *initial, *state, *sum(map(list, points), []), p.first.score(points)]
    return " ".join(str(v) for v in data)


class Paths(unittest.TestCase):
    def test_accounting(self):
        # Allocate remainders without losing an input.
        def cells(probs):
            counts = [int(p.N * value) for value in probs]
            for i in range(p.N - sum(counts)):
                counts[i] += 1
            return counts

        slots = [cells(p.PROB) for _ in range(8)]
        pairs = [cells([a*b for a in p.PROB for b in p.PROB]) for _ in range(7)]
        self.assertTrue(p.assess(slots, pairs)["passed"])
        pairs[5][0] += 1000
        pairs[5][1] -= 1000
        self.assertFalse(p.assess(slots, pairs)["passed"])
        with self.assertRaises(ValueError):
            p.assess(slots, pairs[:-1])
        pairs[5][0] -= 1
        with self.assertRaises(ValueError):
            p.assess(slots, pairs)

    def test_keys_and_damage(self):
        state = [0.0]*6 + [-math.pi/3]*2
        state[0] = 1.5
        row = make_frame(state)
        self.assertEqual(p.frame(row, 0, 1, None)[1], 0)
        with self.assertRaises(ValueError):
            p.frame(row, 0, 2, None)
        with self.assertRaises(ValueError):
            p.frame("", 0, 1, None)
        for pos in [0, 1, 2, 68, 70]:
            fields = row.split()
            fields[pos] = str(float(fields[pos]) + 0.001)
            with self.assertRaises(ValueError):
                p.frame(" ".join(fields), 0, 1, None)
        state[4] = 0.3
        with self.assertRaisesRegex(ValueError, "mixed"):
            p.frame(make_frame(state), 0, 1, None)

    def test_fixed_origin(self):
        start = [0.0]*6 + [0.4, -math.pi/3]
        state = start.copy()
        state[3] = 1.2
        correct = make_frame(state)
        self.assertEqual(p.frame(correct, 0, 1, start)[1], 1)
        rotated = p.first.torsion(p.first.reference(1), 0, 0.4 + math.pi/3)
        wrong = p.first.rigid(rotated, state[:3], state[3:6])
        with self.assertRaisesRegex(ValueError, "errors"):
            p.frame(make_frame(state, wrong), 0, 1, start)

    def test_angles(self):
        state = [0.0]*6 + [-math.pi/3]*2
        state[7] = -3.6
        self.assertEqual(p.frame(make_frame(state), 0, 1, None)[1], 3)
        state[7] = float("nan")
        with self.assertRaises(ValueError):
            p.frame(make_frame(state), 0, 1, None)


if __name__ == "__main__":
    unittest.main()
