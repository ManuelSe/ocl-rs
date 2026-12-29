"""Recount the three-rotor captures with an independent Java angle calculation."""

import math
from subprocess import PIPE

import three_rotors as protocol
from common import Path, local, read, require, run, sha

AUDIT = Path("validation/ensembles/ThreeRotorAudit.java")


def check(report, rows):
    """Check every paired frequency, sign, decision and both trajectory counts."""
    n = 12_288
    radius = math.sqrt(math.log(313_600) / 6144)
    require(report["blocks"] == n and report["slots"] == 112 * n, "study size")
    require(report["radius"] == radius and report["margin"] == 0.10, "interval")
    require(report["boundaryTies"] == 0, "unexpected boundary")
    require(len(rows) == 1569 and len(report["comparisons"]) == 1568, "cell count")
    names = ["CCCCCCl", "ClCCCCC"]
    groups = []
    exhausted = 0
    passed = True
    for i, mode in enumerate((2, 4)):
        groups.append(dict(mode=mode, names=names, discordant=rows[0][i]))
        for slot in range(28):
            totals = [0, 0]
            for state in range(28):
                j = 784 * i + 28 * slot + state
                a, b = rows[j + 1]
                require(0 <= a <= n and 0 <= b <= n, "invalid frequency")
                totals[0] += a
                totals[1] += b
                if state == 27:
                    exhausted += a + b
                effect = (a - b) / n
                inside = effect - radius > -0.10 and effect + radius < 0.10
                passed &= inside
                expected = dict(
                    mode=mode, names=names, slot=slot + 1, state=state,
                    counts=[a, b], effect=effect, inside=inside,
                )
                require(report["comparisons"][j] == expected, f"cell {j}")
            require(totals == [n, n], "incomplete slot")
    require(groups == report["groups"], "trajectory count")
    require(report["equivalent"] is passed, "decision")
    require(report["exhausted"] == exhausted, "stops")
    require(report["frames"] == 112 * n - exhausted, "frames")
    require(report["powerAtZero"] == protocol.plan(), "power")


def main():
    first, second = [local / f"three-rotors-{i}.txt" for i in (1, 2)]
    report = read(local / "three-rotors.json")
    require(report["raw"] == sha(first) == sha(second), "capture mismatch")
    for key, value in protocol.binding().items():
        require(report[key] == value, f"changed input {key}")
    with first.open("rb") as data:
        result = run("java", "-Xmx160m", AUDIT, stdin=data, stdout=PIPE, timeout=240)
    check(report, [list(map(int, row.split())) for row in result.stdout.splitlines()])
    require(sha(first) == report["raw"], "changed capture")
    print("Checked 1,568 contrasts and both trajectory counts. Rust CLOSED.")


if __name__ == "__main__":
    main()
