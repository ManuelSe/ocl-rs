"""Small local histories with a conflicting pair and an independent fix."""

import subprocess
import tempfile
import unittest
from pathlib import Path

from review_merges import check


class ReviewMerges(unittest.TestCase):
    def git(self, *args):
        return subprocess.check_output(["git", *args], cwd=self.repo, text=True).strip()

    def change(self, file, content):
        (self.repo / file).write_text(content + "\n")
        self.git("add", file)
        self.git("commit", "-qm", content)
        return self.git("rev-parse", "HEAD")

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.repo = Path(tmp.name)
        self.git("init", "-q")
        self.git("config", "user.name", "Local check")
        self.git("config", "user.email", "check@example.invalid")
        self.git("config", "commit.gpgSign", "false")
        self.base = self.change("common", "base")
        self.heads = {}
        for name, path in [("left", "common"), ("right", "common"), ("other", "new")]:
            self.git("checkout", "-q", "--detach", self.base)
            self.heads[name] = self.change(path, name)

    def test_conflict_and_hold(self):
        before = self.git("count-objects", "-v")
        with self.assertRaisesRegex(ValueError, "unexpected conflict"):
            check(self.repo, self.base, self.heads, {})
        result = check(self.repo, self.base, self.heads, {"right": "left"})
        self.assertEqual(result["overlapping_pairs"], 1)
        self.assertEqual(result["integrated"], 2)
        self.assertEqual(before, self.git("count-objects", "-v"))
        self.assertEqual(self.git("rev-parse", "HEAD"), self.heads["other"])
        self.assertFalse(self.git("status", "--porcelain"))
        self.change("common", "left")
        self.assertEqual(result["tree"], self.git("rev-parse", "HEAD^{tree}"))

    def test_clean_pair_on_updated_upstream(self):
        self.git("checkout", "-q", "--detach", self.base)
        base = self.change("common", "one\n2\n3\n4\n5\n6\nseven")
        first = self.change("common", "ONE\n2\n3\n4\n5\n6\nseven")
        self.git("checkout", "-q", "--detach", base)
        last = self.change("common", "one\n2\n3\n4\n5\n6\nSEVEN")
        self.git("checkout", "-q", "--detach", base)
        upstream = self.change("common", "one\n2\n3\nFOUR\n5\n6\nseven")
        heads = {"a": first, "b": last}
        result = check(self.repo, upstream, heads, {})
        self.assertEqual(1, result["overlapping_pairs"])
        self.assertEqual(4, len(result["pair_checks"]))
        self.assertEqual(4, len(result["aggregate_checks"]))
        self.change("common", "ONE\n2\n3\nFOUR\n5\n6\nSEVEN")
        self.assertEqual(result["tree"], self.git("rev-parse", "HEAD^{tree}"))

    def test_union_driver_accepts_both_orders_but_changes_contents(self):
        self.git("checkout", "-q", "--detach", self.base)
        base = self.change(".gitattributes", "common merge=union")
        left = self.change("common", "first")
        self.git("checkout", "-q", "--detach", base)
        right = self.change("common", "second")
        with self.assertRaisesRegex(ValueError, "order-dependent pair"):
            check(self.repo, base, {"left": left, "right": right}, {})

    def test_stale_hold(self):
        del self.heads["right"]
        with self.assertRaisesRegex(ValueError, "unexpected conflict"):
            check(self.repo, self.base, self.heads, {"left": "other"})

    def test_effect_already_squashed(self):
        self.git("checkout", "-q", "--detach", self.base)
        self.change("different", "more")
        upstream = self.change("common", "left")
        with self.assertRaisesRegex(ValueError, "already present upstream"):
            check(self.repo, upstream, {"left": self.heads["left"]}, {})

    def test_redundant_change_across_different_commits(self):
        self.git("checkout", "-q", "--detach", self.base)
        self.change("different", "more")
        duplicate = self.change("common", "left")
        # A clean union can hide a draft that contributes no additional change.
        with self.assertRaisesRegex(ValueError, "redundant aggregate change"):
            check(self.repo, self.base, {"A": self.heads["left"], "B": duplicate}, {})

    def test_changed_upstream(self):
        with self.assertRaisesRegex(ValueError, "upstream conflict"):
            check(self.repo, self.heads["left"], {"right": self.heads["right"]}, {})


if __name__ == "__main__":
    unittest.main()
