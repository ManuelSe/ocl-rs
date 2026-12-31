"""Replay a completed verification, then challenge independent copies."""

import shutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import run_evidence as evidence
from common import local, read, sha, write


class ReplayTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.original = sha(evidence.report)
        self.addCleanup(self.assert_untouched)
        files = {"build.json", evidence.report.name}
        for stage, names in evidence.outputs.items():
            files.update(names)
            files.add(evidence.path(stage).name)
        for name in files:
            shutil.copyfile(local / name, self.root / name)

    def assert_untouched(self):
        self.assertEqual(self.original, sha(evidence.report))

    def replace(self, name, change):
        path = self.root / name
        data = read(path)
        change(data)
        write(path, data)

    def rebind(self):
        bound = evidence.binding(self.root)
        stages = {}
        for stage in evidence.outputs:
            stages[stage] = evidence.receipt(stage, bound, self.root)
            write(evidence.path(stage, self.root), stages[stage])
        self.replace(evidence.report.name, lambda r: r.update(stages=stages))

    def rejected(self):
        with self.assertRaises(ValueError):
            evidence.replay(self.root)

    def test_complete(self):
        self.assertEqual(read(evidence.report), evidence.replay(self.root))

    def test_missing_and_linked(self):
        receipt = evidence.path("verify", self.root)
        receipt.unlink()
        self.rejected()
        receipt.symlink_to(evidence.path("verify").resolve())
        self.rejected()

    def test_summary(self):
        self.replace(evidence.report.name, lambda r: r.update(gate="OPEN"))
        self.rejected()

    def test_stale_input(self):
        self.replace("build.json", lambda b: b.update(runtime="unknown"))
        self.rejected()

    def test_rebound_skip(self):
        self.replace("junit.json", lambda d: d.update(skipped=1))
        self.rebind()
        self.rejected()

    def test_rebound_omission(self):
        self.replace("junit.json", lambda d: d["passed"].pop())
        self.rebind()
        self.rejected()

    def test_rebound_discrepancy(self):
        self.replace("challenge.json", lambda d: d["outcomes"].popitem())
        self.rebind()
        self.rejected()

    def test_rebound_mutant(self):
        self.replace("domain-mutations.json", lambda d: d["killed"].pop())
        self.rebind()
        self.rejected()

    def test_rebound_source_line(self):
        # The existing metrics use class and method counters, not source-line entries.
        path = self.root / "jacoco.xml"
        raw = path.read_bytes()
        pos = raw.index(b' ci="') + len(b' ci="')
        end = raw.index(b'"', pos)
        path.write_bytes(raw[:pos] + str(int(raw[pos:end]) + 1).encode() + raw[end:])
        self.rebind()
        with self.assertRaisesRegex(ValueError, "coverage differs from probes"):
            evidence.replay(self.root)

    def test_rebound_invalid_probes(self):
        (self.root / "jacoco.exec").write_bytes(b"not execution data")
        self.rebind()
        with self.assertRaisesRegex(ValueError, "cannot render JaCoCo"):
            evidence.replay(self.root)

    def test_missing_and_linked_probes(self):
        path = self.root / "jacoco.exec"
        path.unlink()
        self.rejected()
        path.symlink_to((local / "jacoco.exec").resolve())
        self.rejected()

    def test_rebound_coverage(self):
        self.replace("reach.json", lambda d: d["totals"].update(entered=0))
        self.rebind()
        self.rejected()


if __name__ == "__main__":
    unittest.main()
