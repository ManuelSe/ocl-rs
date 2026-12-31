"""Negative controls for the independent array reader."""

import unittest

from number_grid import LETTERS, read


class PackedArrayTest(unittest.TestCase):
    def setUp(self):
        # Two three-bit differences from -1, with the upper one equal to seven.
        self.packed = 3 | (2 << 8) | (0xFFFFFFFF << 40) | (7 << 75)

    def encode(self, value):
        bits = "".join(f"{(value >> shift) & 0xffffffff:032b}" for shift in (0, 32, 64))
        return "".join(LETTERS[int(bits[i : i + 6], 2)] for i in range(0, len(bits), 6))

    def test_signed_origin(self):
        self.assertEqual(read(self.encode(self.packed), 2, 3, False), (-1, 1, [-1, 6], [0, 7]))

    def test_corrupt_header_or_unused_bit(self):
        for bit in (0, 8, 78, 95):
            with self.subTest(bit=bit), self.assertRaisesRegex(ValueError, "header"):
                read(self.encode(self.packed ^ (1 << bit)), 2, 3, False)

    def test_incomplete_or_extra_word(self):
        text = self.encode(self.packed)
        for changed in (text[:-1], text + "0"):
            with self.subTest(changed=changed), self.assertRaisesRegex(ValueError, "padding"):
                read(changed, 2, 3, False)


if __name__ == "__main__":
    unittest.main()
