"""Check natural inverse lookup paths in one common molecular frame."""

from collections import Counter
import fcntl
import hashlib
from itertools import combinations, product
import math

import natural_inverse_capture as design
import handed_angles

from common import local, read, require, sha, write
from powered import sub

STATES = "ABCD-"
PEAKS = ((289,), (186, 293), (62, 182, 282, 300))
ELEMENTS = ((8, 9), (53, 8), (16, 8))


def nearest(value, centers):
    distances = [abs(math.remainder(value - a, 360)) for a in centers]
    best = min(distances)
    eligible = [i for i, d in enumerate(distances) if d - best <= 1e-8]
    return STATES[eligible[0]], best, len(eligible) > 1


STRATEGIES = {2: "pure", 4: "adaptive"}
PAIRS = ((0, 1), (2, 3), (0, 2), (1, 3))
BONDS = tuple(combinations(range(5), 2))


def frame(line, seed, index, strategy, slot):
    fields = line.split()
    require(
        fields[:4] == [str(strategy), str(slot), str(seed), design.CASES[index]], "return identity"
    )
    if fields[4:] == ["exhausted"]:
        return "-", None, None
    require(len(fields) == 34, "frame length")
    order = (2, 1, 0, 3, 4) if index % 2 else (3, 2, 4, 1, 0)
    elements = [int(fields[4 + i * 4]) for i in order]
    xno, zno = ELEMENTS[index // 4]
    require(elements == [6, 6, zno, 6, xno], "elements")
    bonds = dict(zip(BONDS, map(int, fields[24:]), strict=True))
    for i, j in BONDS:
        adjacent = (i, j) in ((0, 1), (1, 2), (1, 3), (3, 4))
        require(bonds[tuple(sorted((order[i], order[j])))] == int(adjacent), "bond order")
    points = [tuple(map(float, fields[5 + i * 4 : 8 + i * 4])) for i in order]
    require(all(math.isfinite(v) for p in points for v in p), "nonfinite coordinates")
    methyl, center, substituent, methylene, end = points
    x, y, z = (sub(p, center) for p in (methyl, substituent, methylene))
    scale = math.prod(math.hypot(*p) for p in (x, y, z))
    require(0 < scale < math.inf, "bond lengths")
    volume = math.fsum(x[i] * (y[i - 2] * z[i - 1] - y[i - 1] * z[i - 2]) for i in range(3))
    mirror = index % 4 >= 2
    orientation = (-volume if mirror else volume) / scale
    require(math.isfinite(orientation) and orientation > 1e-8, "configuration")
    points = substituent, center, methylene, end
    value = handed_angles.angle(*points)
    require(math.isfinite(value), "dihedral")
    value = value if mirror else -value
    state, error, tie = nearest(value, PEAKS[index // 4])
    return state, orientation, (round(value) % 360, error, tie)


def path(lines, seed, index, strategy, stats):
    states = ""
    minimum = math.inf
    for slot in range(1, 5):
        state, volume, measurement = frame(next(lines, ""), seed, index, strategy, slot)
        if volume is not None:
            require("-" not in states, "return after exhaustion")
            minimum = min(minimum, volume)
            angle, error, tie = measurement
            stats["angle"][angle] += 1
            stats["ties"] += int(tie)
            stats["maximum"] = max(stats["maximum"], error)
        states += state
    require(states[0] != "-", "empty path")
    return states, minimum


def inspect(lines):
    counts = {(i, s): Counter() for i in range(len(design.CASES)) for s in STRATEGIES}
    details = {(i, s): dict(angle=Counter(), ties=0, maximum=0.0) for i, s in counts}
    minimum = math.inf
    for seed in design.SEEDS:
        for index, strategy in counts:
            seq, volume = path(lines, seed, index, strategy, details[index, strategy])
            counts[index, strategy][seq] += 1
            minimum = min(minimum, volume)
    require(next(lines, None) is None, "trailing frame")
    result = compare(counts, minimum)
    result["details"] = {
        design.CASES[i]
        + "/"
        + STRATEGIES[s]: dict(
            ties=v["ties"], maximum=v["maximum"], angle={str(a): n for a, n in v["angle"].items()}
        )
        for (i, s), v in details.items()
    }
    return result


def margins(tally):
    require(sum(tally.values()) == design.N and all(v > 0 for v in tally.values()), "sample size")
    totals = {"path:" + "".join(s): 0 for s in product(STATES, repeat=4)}
    for i in range(4):
        for label in STATES:
            totals[f"slot{i+1}:{label}"] = 0
    for seq, count in tally.items():
        require(
            "path:" + seq in totals and seq[0] != "-" and seq.rstrip("-").find("-") < 0,
            "invalid path",
        )
        totals["path:" + seq] = count
        for i, label in enumerate(seq, 1):
            totals[f"slot{i}:{label}"] += count
    return totals


def compare(counts, minimum):
    power = design.plan()
    series = {}
    tests = []
    failures = []
    maximum = 0
    for h, atom in enumerate(("OF", "IO", "SO")):
        for code, strategy in STRATEGIES.items():
            group = [counts[4 * h + i, code] for i in range(4)]
            series[f"{atom}/{strategy}"] = group
            totals = list(map(margins, group))
            for left, right in PAIRS:
                for label, a in totals[left].items():
                    b = totals[right][label]
                    difference = a - b
                    maximum = max(maximum, abs(difference))
                    key = f"{atom}/{strategy}/{left}-{right}/{label}"
                    tests.append([key, a, b, difference])
                    if abs(difference) / design.N + design.RADIUS >= design.MARGIN:
                        failures.append(key)
    require(len(set(t[0] for t in tests)) == len(tests) == design.EFFECTS, "incomplete family")
    return dict(
        seeds=design.N,
        margin=design.MARGIN,
        radius=design.RADIUS,
        power=power,
        minimumVolume=minimum,
        largest=maximum / design.N,
        sequences=series,
        comparisons=tests,
        failed=failures,
    )


def digest(path):
    with path.open("rb") as raw:
        return hashlib.file_digest(raw, "sha256").hexdigest()


def main():
    receipt = read(local / "inverse-capture.json")
    first, second = (local / f"natural-inverse-{n}.txt" for n in (1, 2))
    require(design.binding() == {k: v for k, v in receipt.items() if k != "capture"}, "inputs")
    require(digest(first) == digest(second) == receipt["capture"], "capture mismatch")
    with first.open() as lines:
        report = inspect(lines)
    require(digest(first) == receipt["capture"], "changed during analysis")
    report.update(inputs=receipt, comparator=sha(__file__), normals=sha(handed_angles.__file__))
    write(local / "inverse-paths.json", report)
    print(
        len(report["comparisons"]),
        "comparisons",
        len(report["failed"]),
        "failed",
        report["largest"],
        report["minimumVolume"],
    )
    require(not report["failed"], "equivalence screen failed")


if __name__ == "__main__":
    with (local / "natural-inverse.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_SH)
        main()
