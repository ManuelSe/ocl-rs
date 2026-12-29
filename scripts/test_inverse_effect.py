"""Check the single-row intervention, replay and control binding with synthetic records."""

import unittest
from test_handed_conformers import make
from inverse_capture import INDEX, KEY, FILES, transform
from inverse_effect import matching_forward


class InverseControl(unittest.TestCase):
    def setUp(self):
        self.data = {
            k: b"".join(f"{k}{i}\n".encode() for i in range(7382)) for k in FILES
        }
        ids = self.data["ID"].splitlines(keepends=True)
        ids[INDEX : INDEX + 2] = [KEY + b"\n", KEY[:-1] + b">\n"]
        self.data.update(ID=b"".join(ids), lengths=b"unchanged")

    def test_transform(self):
        output = transform(self.data)
        self.assertEqual(output["bondLengthData.txt"], b"unchanged")
        self.assertEqual(len(output), 6)
        for k in FILES:
            expected = self.data[k].splitlines(keepends=True)
            del expected[INDEX]
            self.assertEqual(output["torsion" + k + ".txt"], b"".join(expected))

    def test_bad_inputs(self):
        for key, value in [
            ("ID", self.data["ID"].replace(KEY, b"other")),
            ("ID", self.data["ID"].replace(b"ID0\n", b"ID1\n")),
            ("ID", self.data["ID"].replace(KEY[:-1] + b">", b"other")),
            ("Range", self.data["Range"] + b"x\n"),
        ]:
            with self.assertRaises(ValueError):
                transform(dict(self.data, **{key: value}))

    def test_replay(self):
        rows = [make(i, j) for i in range(4) for j in (1, 2, 3)]

        def run(a, b):
            return list(matching_forward(iter(a), iter(b), [1]))

        self.assertEqual(run(rows, rows), rows)
        reflected = rows.copy()
        reflected[7] = make(2, 2, anti=True)
        self.assertEqual(run(rows, reflected), reflected)
        for delta in (rows[:-1], rows + [rows[-1]], [rows[0] + " "] + rows[1:]):
            with self.assertRaises(ValueError):
                run(rows, delta)
            with self.assertRaises(ValueError):
                run(delta, rows)


if __name__ == "__main__":
    unittest.main()
