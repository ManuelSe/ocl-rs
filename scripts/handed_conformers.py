"""Validate absolute configuration and paired torsion frequencies for 2-chlorobutane."""

from collections import Counter
import fcntl
from itertools import combinations
import math

import handed_capture as design
from common import read, require, local, sha, write
from powered import sub
import two_rotors


def frame(line, seed, index, slot):
    name = tuple(design.cases)[index]
    path = design.cases[name]
    fields = line.split()
    require(fields[:3] == [str(slot), str(seed), name], "unexpected return")
    if fields[3:] == ["exhausted"]:
        return "-", None
    require(len(fields) == 33, "incomplete geometry")
    elements = [int(fields[3 + 4 * i]) for i in path]
    require(elements == [6, 6, 17, 6, 6], "wrong elements")
    bonds = dict(zip(combinations(range(5), 2), map(int, fields[23:]), strict=True))
    for i, j in combinations(range(5), 2):
        expected = (i, j) in {(0, 1), (1, 2), (1, 3), (3, 4)}
        require(
            bonds[tuple(sorted((path[i], path[j])))] == int(expected), "wrong graph"
        )
    points = [tuple(map(float, fields[4 + 4 * i : 7 + 4 * i])) for i in path]
    require(all(math.isfinite(v) for p in points for v in p), "nonfinite geometry")
    a, b, c, d, e = points
    x, y, z = (sub(point, b) for point in (a, c, d))
    scale = math.prod(math.hypot(*v) for v in (x, y, z))
    volume = sum(x[i] * (y[i - 2] * z[i - 1] - y[i - 1] * z[i - 2]) for i in range(3))
    mirror = index >= 2
    require(math.isfinite(scale) and scale > 0, "degenerate bonds")
    orientation = (-volume if mirror else volume) / scale
    require(orientation > 1e-8, "inverted or degenerate centre")
    sector, tie = two_rotors.sector(c, b, d, e)
    require(not tie, "boundary angle")
    return ("ANP" if mirror else "APN")[sector], orientation


def stream(lines, seed, index):
    states, minimum = "", 1.0
    for slot in (1, 2, 3):
        state, orientation = frame(next(lines, ""), seed, index, slot)
        if orientation is not None:
            require("-" not in states, "geometry after exhaustion")
            minimum = min(minimum, orientation)
        states += state
    require(states[0] != "-", "no conformer")
    return states, minimum


def inspect(lines):
    counts = [Counter() for _ in range(4)]
    minimum = 1.0
    for seed in design.seeds:
        for index, tally in enumerate(counts):
            states, orientation = stream(lines, seed, index)
            tally[states] += 1
            minimum = min(minimum, orientation)
    require(next(lines, None) is None, "extra record")
    return compare(counts, minimum)


def compare(counts, minimum):
    tests = []
    for left, right in ((0, 1), (2, 3), (0, 2), (1, 3)):
        for slot in range(3):
            for label in "APN-":

                def frequency(index):
                    hist = counts[index]
                    require(sum(hist.values()) == design.N, "incomplete sample")
                    return (
                        sum(v for k, v in hist.items() if k[slot] == label) / design.N
                    )

                delta = frequency(left) - frequency(right)
                tests.append(
                    dict(
                        pair=[left, right],
                        slot=slot + 1,
                        state=label,
                        delta=delta,
                        interval=[delta - design.RADIUS, delta + design.RADIUS],
                        passed=abs(delta) + design.RADIUS < design.MARGIN,
                    )
                )
    require(len(tests) == design.EFFECTS, "missing effect")
    return dict(
        tests=tests,
        counts=counts,
        forms=list(design.cases),
        minimumOrientation=minimum,
        powerLowerBound=design.plan(),
        passed=all(t["passed"] for t in tests),
    )


def main():
    path = local / "handed-results.json"
    path.unlink(missing_ok=True)
    receipt = local / "handed-inputs.json"
    raw = local / "handed-1.txt"
    inputs = dict(**design.binding(), capture=sha(raw))
    require(inputs == read(receipt), "stale capture")
    require(inputs["capture"] == sha(local / "handed-2.txt"), "replay mismatch")
    with raw.open() as lines:
        result = inspect(lines)
    require(inputs == dict(**design.binding(), capture=sha(raw)), "changed capture")
    write(
        path,
        dict(
            **result,
            **inputs,
            comparator=sha(__file__),
            sector=sha(two_rotors.__file__)
        ),
    )
    print(result["counts"], result["minimumOrientation"])
    require(result["passed"], "inspect handed torsion effects")


if __name__ == "__main__":
    with (local / "handed.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
