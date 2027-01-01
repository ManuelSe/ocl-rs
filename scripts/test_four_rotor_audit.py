"""Synthetic chains for the standalone Java recount. No generator or COD data required."""

from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

PATHS = {
    "CCCCCCCl": (0, 1, 2, 3, 4, 5, 6),
    "ClCCCCCC": (6, 5, 4, 3, 2, 1, 0),
    "C(CCCCl)CC": (6, 5, 0, 1, 2, 3, 4),
}
SEED = int(sha256(b"ocl-four-rotors-v1/0").hexdigest()[:12], 16)


def walk(digits):
    # Orthogonal unit steps. Repeat the earlier vector for anti.
    # For a quarter turn choose the signed third axis by the right-hand rule.
    steps = [(1, 0, 0), (0, 1, 0)]
    for digit in digits:
        a, b = steps[-2:]
        if digit == 0:
            step = a
        else:
            x = a.index(1) if 1 in a else a.index(-1)
            y = b.index(1) if 1 in b else b.index(-1)
            sign = 1 if (y - x) % 3 == 1 else -1
            step = [0, 0, 0]
            step[3 - x - y] = sign * a[x] * b[y] * (1 if digit == 1 else -1)
        steps.append(step)
    points = [(0, 0, 0)]
    for step in steps:
        points.append(tuple(p + 1.5 * s for p, s in zip(points[-1], step, strict=True)))
    return points


def synthetic():
    lines = []
    result = bytearray()
    for mode in [2, 4]:
        for name, path in PATHS.items():
            for slot, digits in enumerate(product(range(3), repeat=4), 1):
                points = walk(digits)
                fields = [mode, slot, SEED, name]
                for i in range(7):
                    n = path.index(i)
                    fields.extend([17 if n == 6 else 6, *points[n]])
                fields.extend(
                    int(abs(path.index(i) - path.index(j)) == 1)
                    for i, j in combinations(range(7), 2)
                )
                lines.append(" ".join(map(str, fields)))
                squared = sum(x * x for x in points[-1])
                result.extend([slot - 1, sum(1 << i for i in range(4) if squared < (4 + i) ** 2)])
            lines.append(f"{mode} 82 {SEED} {name} exhausted")
            result.extend([81, 0])
    return lines, bytes(result)


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        build = TemporaryDirectory()
        cls.addClassCleanup(build.cleanup)
        source = Path(__file__).resolve().parents[1] / "validation/ensembles/FourRotorAudit.java"
        subprocess.run(["javac", "-proc:none", "-d", build.name, source], timeout=60, check=True)
        cls.cmd = [
            "java",
            "-ea",
            "-Xmx96m",
            "-XX:ActiveProcessorCount=2",
            "-cp",
            build.name,
            "FourRotorAudit",
        ]
        cls.rows, cls.expected = synthetic()

    def check_rows(self, rows, error=None, count=1):
        output = subprocess.run(
            self.cmd + [str(count)],
            input=("\n".join(rows) + "\n").encode(),
            capture_output=True,
            timeout=20,
        )
        if error:
            self.assertNotEqual(output.returncode, 0)
            self.assertIn(error, output.stderr.decode())
        else:
            self.assertEqual(output.returncode, 0, output.stderr)
            self.assertEqual(output.stdout, self.expected)

    def test_sectors(self):
        self.check_rows(self.rows)

    def test_reject(self):
        for i, value, reason in [
            (0, "4", "schedule"),
            (1, "9", "schedule"),
            (2, "0", "schedule"),
            (3, "ClCCCCCC", "schedule"),
            (4, "17", "element"),
            (5, "NaN", "nonfinite vector"),
            (6, "Infinity", "nonfinite vector"),
            (32, "2", "bond order"),
            (33, "1", "bond order"),
        ]:
            with self.subTest(field=i):
                first = self.rows[0].split()
                first[i] = value
                self.check_rows([" ".join(first), *self.rows[1:]], reason)
        self.check_rows(self.rows[:-1], "truncated input")
        self.check_rows(self.rows + self.rows[:1], "extra input")
        first = self.rows[0].split()
        self.check_rows([" ".join(first[:-1]), *self.rows[1:]], "column count")
        self.check_rows([" ".join(first[:4] + ["exhausted"]), *self.rows[1:]], "invalid exhaustion")
        rows = self.rows.copy()
        rows[1] = " ".join(rows[1].split()[:4] + ["exhausted"])
        self.check_rows(rows, "unexpected return")
        rows = self.rows.copy()
        rows[81] = " ".join(rows[81].split()[:4] + first[4:])
        self.check_rows(rows, "unexpected return")
        for count in [0, 16385]:
            self.check_rows([], "block count", count)
        for atom, reason in [(1, "central bond length"), (0, "degenerate planes")]:
            changed = first.copy()
            start = 5 + 4 * atom
            changed[start : start + 3] = first[start + 4 : start + 7]
            self.check_rows([" ".join(changed), *self.rows[1:]], reason)


if __name__ == "__main__":
    unittest.main()
