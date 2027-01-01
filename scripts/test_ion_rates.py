from unittest import TestCase, main
from ion_rates import parse


class Rates(TestCase):
    def rate(self, rows):
        return list(parse(dict(warmups=1, samples=2), 2, [(4, "open", 8)], iter(rows)))

    def test_wall_rate(self):
        rows = [f"4,open,8,{i},{wall},1,1" for i, wall in enumerate((1, 1000000, 2000000), -1)]
        self.assertEqual(self.rate(rows), [(4, "open", 12000, [1, 2])])

    def test_damaged(self):
        r = [f"4,open,8,{i},10,1,2" for i in range(-1, 2)]
        for rows in (
            r[:2],
            r[::-1],
            r + r,
            r[:2] + [r[2][:-2]],
            r[:2] + [r[2] + "0"],
            r[:2] + [r[2].replace("open", "short")],
        ):
            with self.assertRaises(ValueError):
                self.rate(rows)


if __name__ == "__main__":
    main()
