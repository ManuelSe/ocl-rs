"""Challenge diagnostic isolation and byte-level replay of synthetic graphs."""

import os
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
import unittest

from bridges import compare_streams, jar, probe
from common import Path, read, sha


class BridgeReplay(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.raw = self.folder / "123.tsv"
        self.raw.write_bytes(b"123\t00000\n123\t00001\n")
        self.files = [self.folder / f"123-{j}.tsv" for j in range(2)]
        self.report = self.folder / "replay-123.json"

    def test_separate_launcher_output(self):
        run(["javac", "-proc:none", "-cp", jar, "-d", self.folder, probe], check=True)
        cp = os.pathsep.join(map(str, (self.folder, jar)))
        for flags, dst in zip(([], ["-Xlog:gc=info:stdout"]), self.files, strict=True):
            completed = run(
                ["java", "-ea", *flags, "-cp", cp, "BridgeCorpus", dst],
                input=self.raw.read_bytes(), stdout=PIPE, check=True, timeout=30,
            )
            if flags:
                self.assertTrue(completed.stdout)
            rows = dst.read_bytes().splitlines()
            self.assertEqual([b"\t".join(r.split(b"\t")[:2]) for r in rows],
                             self.raw.read_bytes().splitlines())
            self.assertTrue(all(r.count(b"\t") == 5 for r in rows))
        self.assertEqual(sha(self.files[0]), compare_streams(self.folder, "123"))
        self.assertFalse(self.report.exists())

    def test_first_difference(self):
        first = b"123\t00000\tA\t11222\t33344\t333444\n"
        last = b"123\t00001\tB\t11221\t33344\t333444\n"
        original, second = self.files
        original.write_bytes(first + last)
        for damage, fields in (
            (last.replace(b"B", b"C"), ["IDCode"]),
            (last.replace(b"11221", b"11222").replace(b"33344", b"33355"),
             ["hydrogens", "atomRings", "bondRings"]),
            (b"", ["length"]),
            (b"\xff" * 500 + b"\n", ["framing"]),
        ):
            with self.subTest(fields=fields):
                second.write_bytes(first + damage)
                with self.assertRaisesRegex(ValueError, "123 row 2"):
                    compare_streams(self.folder, "123")
                info = read(self.report)
                self.assertEqual(fields, info["differences"])
                self.assertEqual([sha(original), sha(second)], info["streams"])
                self.assertEqual(last.hex(), info["first"]["prefixHex"])
                if damage:
                    self.assertEqual(damage[:256].hex(), info["second"]["prefixHex"])
                else:
                    self.assertIsNone(info["second"])
        second.write_bytes(original.read_bytes())
        compare_streams(self.folder, "123")
        self.assertFalse(self.report.exists())


if __name__ == "__main__":
    unittest.main()
