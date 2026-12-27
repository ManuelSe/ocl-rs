"""Independent geometry, decision and capture integrity checks."""

import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import two_rotors as t


class TwoRotorTest(unittest.TestCase):
    def test_sector_boundaries(self):
        # The projected reference direction is +x, along a +z axis.
        origin = (0, 0, 0)
        axis = (0, 0, 1.5)
        for sign, side in ((1, 1), (-1, 2)):
            for x, expected in (
                (-1.001, (0, False)),
                (-1, (side, True)),
                (-0.999, (side, False)),
            ):
                end = (x, sign * math.sqrt(3), 2)
                self.assertEqual(t.sector((1, 0, 0.4), origin, axis, end), expected)
        self.assertEqual(t.sector((1, 0, 0), origin, axis, (1, 0, 1.5)), (2, True))

    def test_rigid_motion_and_mirror(self):
        p = ((1, 0, 0), (0, 0, 0), (0, 0, 1.5), (0, 1, 1.5))
        moved = [(z + 5, x - 1, y + 2) for x, y, z in p]
        reflected = [(-x, y, z) for x, y, z in moved]
        self.assertEqual(t.sector(*moved), (1, False))
        self.assertEqual(t.sector(*reversed(moved)), (1, False))
        self.assertEqual(t.sector(*reflected), (2, False))

    def test_prespecified_controls(self):
        self.assertEqual(
            t.controls(),
            dict(rejected=13, largestAcceptedCount=429, jointShiftRejected=True),
        )
        self.assertGreater(t.plan(), 0.998)

    def test_schedule(self):
        for invalid in (
            [0] + t.seeds[1:],
            t.seeds[:-1] + t.seeds[:1],
            [t.powered.seeds[0]] + t.seeds[1:],
            [t.transitions.seeds[0]] + t.seeds[1:],
        ):
            with patch.object(t, "seeds", invalid), self.assertRaises(ValueError):
                t.plan()

    def test_invalid_blocks(self):
        for value in [(-1, 0), (9, 0), (0, -1), (0, 3), (0.5, 0)]:
            with self.assertRaisesRegex(ValueError, "invalid"):
                t.compare([[[value] * 3] * 4])
        with self.assertRaisesRegex(ValueError, "short stream"):
            t.compare([[[]] * 4])
        with self.assertRaisesRegex(ValueError, "missing traversal"):
            t.compare([[]])

    def test_replay(self):
        with tempfile.TemporaryDirectory() as scratch, patch.object(
            t, "local", Path(scratch)
        ):
            for i in (1, 2):
                (t.local / f"two-rotors-{i}.txt").write_text(str(i))
            with self.assertRaisesRegex(ValueError, "replay drift"):
                t.inspect()


if __name__ == "__main__":
    unittest.main()
