"""Exercise candidate replay using temporary copies. No raw fixture output is promoted."""

import copy
from tempfile import TemporaryDirectory
import unittest

from common import Path, read, write, sha, loads, dump, local
from alkene_traces import capture, replay


class AlkeneReplay(unittest.TestCase):
    def test_candidate(self):
        with TemporaryDirectory(dir=local) as tmp:
            folder = Path(tmp)
            batch = capture(folder)
            target = folder / "alkenes.jsonl"
            index = folder / "alkene-inputs.json"
            original = read(index)
            self.assertEqual(original["checks"], 280)
            self.assertEqual(replay(folder), batch)
            bad = copy.deepcopy(original)
            bad["jar"] = "0" * 64
            write(index, bad)
            with self.assertRaisesRegex(ValueError, "input binding"):
                replay(folder)
            write(index, original)
            lines = target.read_text().splitlines()
            row = loads(lines[0])
            row["observations"][0]["bonds"][0]["parity"] = 2
            lines[0] = dump(row)
            target.write_text("\n".join(lines) + "\n")
            with self.assertRaisesRegex(ValueError, "altered trace"):
                replay(folder)
            write(index, dict(original, observations=sha(target)))
            with self.assertRaisesRegex(ValueError, "straight-retain parity"):
                replay(folder)
            lines[0] = lines[0].replace('{"id":', '{"id":"other","id":', 1)
            target.write_text("\n".join(lines) + "\n")
            write(index, dict(original, observations=sha(target)))
            with self.assertRaises(ValueError):
                replay(folder)


if __name__ == "__main__":
    unittest.main()
