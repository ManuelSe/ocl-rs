"""State archive checks with asymmetric streams and malformed rows."""

from tempfile import TemporaryDirectory
import unittest

from common import Path, read, write

import depth_archive as archive
from test_return_depth import synthetic


class ArchiveTest(unittest.TestCase):
    def test_order(self):
        names = ("CCCCC", "C(CCC)C", "CCCCCl", "ClCCCC")
        rows = [line for m in (2, 3) for i, name in enumerate(names)
                for line in synthetic(m, name, i + 1 + 4 * (m - 2))]
        states = list(archive.encode(iter(rows), [17]))
        expected = "".join("0" * n + "9" * (10 - n) for n in range(1, 9))
        self.assertEqual(states, [f"17 {expected}\n"])
        for bad in (rows[:-1], rows + rows[:1], rows[::-1]):
            with self.assertRaises(ValueError):
                list(archive.encode(iter(bad), [17]))

    def test_pairs(self):
        rows = ["17 " + "0" * 80 + "\n", "23 " + "0" * 60 + "1234567809" + "0" * 10 + "\n"]
        bins, different = archive.count(iter(rows), [17, 23])
        self.assertEqual(sum(bins.values()), 160)
        self.assertEqual(different, {(2, 0): 0, (2, 1): 0, (3, 0): 0, (3, 1): 1})
        self.assertEqual(bins[3, 1, 8, 8, 0], 1)
        self.assertEqual(bins[3, 1, 10, 9, 0], 1)
        self.assertEqual(bins[3, 1, 10, 0, 1], 2)
        self.assertEqual(bins[2, 1, 10, 0, 0], 2)

    def test_malformed(self):
        good = "17 " + "0" * 80 + "\n"
        for bad in [[], [good, good], [good[1:]], [good[:-1]], [good + "\n"],
                    [good.replace("00", "a0", 1)], [good.replace("00", "09", 1)],
                    [good.replace("00", "０0", 1)], [good.replace("0" * 10, "9" * 10, 1)]]:
            with self.assertRaises(ValueError):
                archive.count(iter(bad), [17])

    def test_archive_changes(self):
        def changes():
            yield ("boundaryTies",), False
            yield ("frames",), 0
            yield ("comparisons", 0, "state"), False
            yield ("groups", 0, "discordant"), 1
            yield ("extra",), True
            yield ("comparisons", 0, "inside"), 1
            yield ("probe",), "0" * 64
            yield ("equivalent",), False

        source = Path("reports")
        with TemporaryDirectory() as directory:
            target = Path(directory)
            report_file = target / "return-depth.json"
            streams = target / "return-depth.txt"
            states = (source / streams.name).read_bytes()
            streams.write_bytes(states)

            def challenge(damaged_checksum=False):
                write(target / "return-depth-index.json", archive.index(target))
                if damaged_checksum:
                    streams.write_bytes(states + b"\n")
                with self.assertRaises(ValueError):
                    archive.verify(target)

            for path, value in changes():
                with self.subTest(path=path):
                    report = read(source / report_file.name)
                    item = report
                    for field in path[:-1]:
                        item = item[field]
                    item[path[-1]] = value
                    write(report_file, report)
                    challenge()

            report_file.write_bytes((source / report_file.name).read_bytes())
            rows = states.splitlines(keepends=True)
            streams.write_bytes(b"".join(reversed(rows)))
            challenge()
            seed, digits = rows[0].split()
            for replacement in (digits[:1] + b"90" + digits[3:],
                                str((int(digits[:1]) + 1) % 9).encode() + digits[1:]):
                streams.write_bytes(seed + b" " + replacement + b"\n" + b"".join(rows[1:]))
                challenge()
            streams.write_bytes(states)
            challenge(damaged_checksum=True)


if __name__ == "__main__":
    unittest.main()
