import math
import unittest
from pose_accuracy import BASE, SCALE, assess, compare, observations, sign, transform

IDENTITY = [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]


class PoseAccuracyTest(unittest.TestCase):
    def test_score(self):
        exact = assess(1000, 0, 0, 1, IDENTITY)
        self.assertEqual(1, exact["exact"])
        self.assertEqual(1, exact["smooth"])
        # Largest pair distance is sqrt(10), strictly below 3.2.
        self.assertEqual(16, len(exact["kept"]))
        self.assertEqual(0, exact["residual"])
        moved = assess(
            1000, 0, 0, 0.5, [v + (100 if i % 3 == 0 else 0) for i, v in enumerate(IDENTITY)]
        )
        self.assertEqual(0, moved["exact"])
        self.assertEqual(0.5, moved["residual"])
        d = compare(
            {(1000, 0, 0): exact, (1000, 0, 1): exact}, {(1000, 0, 0): moved, (1000, 0, 1): exact}
        )["stretch"]["counts"]
        self.assertEqual(1, d["cutoffChange"])
        self.assertEqual(1, d["exact-lower"])

    def test_frames(self):
        for v in (-1, 0, 1.001, math.nan):
            with self.assertRaises(ValueError):
                transform(BASE, IDENTITY[:-1] + [v])
        rotated = transform([(4, 3, 2)], [1, 2, 3, 1, 3, 3, 0, 2, 3, 1, 2, 4])
        self.assertEqual([(-2, 6, 5)], rotated)

    def test_pairs(self):
        self.assertEqual("same", sign(-1e-13))
        self.assertEqual("higher", sign(2e-12))
        self.assertEqual("lower", sign(-2e-12))
        line = "1000 0 0 1 " + " ".join(map(str, IDENTITY))
        for group in (
            [line],
            [line, line],
            [line.replace("1000", "1010")],
            [line.replace(" 1 ", " nan ", 1)],
        ):
            with self.assertRaises(ValueError):
                observations(group)

    def test_rigid_control(self):
        c, s = math.cos(0.5), math.sin(0.5)
        frame = [0, 0, 0, c, -s, 0, s, c, 0, 0, 0, 1]
        for factor in SCALE:
            row = assess(factor, 17, 1, 1, frame)
            self.assertAlmostEqual(1, row["exact"], places=13)
            self.assertAlmostEqual(1, row["smooth"], places=13)


if __name__ == "__main__":
    unittest.main()
