"""Five-atom chains with two coupled rotors, development screen."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
from itertools import combinations
import math
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

import powered
import transitions
from common import Path, jar, local, require, run, sha, write

probe = Path("validation/ensembles/TwoRotorProbe.java")
cases = {
    "CCCCC": (0, 1, 2, 3, 4),
    "C(CCC)C": (4, 0, 1, 2, 3),
    "CCCCCl": (0, 1, 2, 3, 4),
    "ClCCCC": (4, 3, 2, 1, 0),
}
N, EFFECTS, MARGIN = 8192, 54, 0.1
RADIUS = math.sqrt(2 * math.log(2 * EFFECTS / 0.01) / N)
seeds = [
    int.from_bytes(
        hashlib.sha256(f"ocl-two-rotors-v1/{i}".encode()).digest()[:6], "big"
    )
    for i in range(N)
]


def plan():
    require(len(set(seeds)) == N and 0 not in seeds, "invalid schedule")
    require(set(seeds).isdisjoint(powered.seeds + transitions.seeds), "reused block")
    risk = 2 * EFFECTS * math.exp(-N * (MARGIN - RADIUS) ** 2 / 2)
    require(RADIUS < MARGIN and risk < 0.01, "insufficient power")
    return 1 - risk


def capture():
    plan()
    with TemporaryDirectory() as build:
        run("javac", "-proc:none", "-cp", jar, "-d", build, probe, timeout=60)

        def shard(start):
            return run(
                "java",
                "-Xmx256m",
                "-cp",
                os.pathsep.join([build, str(jar)]),
                "TwoRotorProbe",
                *cases,
                input="".join(f"{s}\n" for s in seeds[start : start + 512]).encode(),
                stdout=PIPE,
                timeout=900,
            ).stdout

        for attempt, workers in enumerate((3, 5), 1):
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"two-rotors-{attempt}.txt").open("wb") as out:
                    for chunk in pool.map(shard, range(0, N, 512)):
                        out.write(chunk)


def sector(a, b, c, d):
    axis = powered.sub(c, b)
    length = math.hypot(*axis)
    require(1.1 < length < 1.8, "central length")
    unit = [v / length for v in axis]

    def project(v):
        dot = powered.dot(v, unit)
        return powered.sub(v, [dot * x for x in unit])

    x, y = project(powered.sub(a, b)), project(powered.sub(d, c))
    scale = math.hypot(*x) * math.hypot(*y)
    require(scale > 0.25, "degenerate projection")
    cosine = powered.dot(x, y) / scale
    signed = sum(
        unit[i] * (x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2]) for i in range(3)
    )
    state = 0 if cosine < -0.5 else (1 if signed > 0 else 2)
    return state, cosine == -0.5 or (signed == 0 and cosine >= -0.5)


def frame(line, slot, seed, name):
    f = line.split()
    require(
        len(f) == 33 and f[:3] == [str(slot), str(seed), name],
        "slot, order or early exhaustion",
    )
    path = cases[name]
    elements = [int(f[3 + 4 * i]) for i in path]
    require(elements == [6, 6, 6, 6, 17 if "Cl" in name else 6], "atomic numbers")
    points = [tuple(map(float, f[4 + 4 * i : 7 + 4 * i])) for i in path]
    require(all(math.isfinite(x) for p in points for x in p), "nonfinite")
    for (i, j), value in zip(combinations(range(5), 2), f[23:], strict=True):
        adjacent = abs(path.index(i) - path.index(j)) == 1
        require(int(value) == int(adjacent), "connectivity")
    first, second = sector(*points[:4]), sector(*points[1:])
    return 3 * first[0] + second[0], int(first[1]) + int(second[1])


def rows(lines, schedule):
    for seed in schedule:
        yield [
            [frame(next(lines, ""), slot, seed, name) for slot in (1, 2, 3)]
            for name in cases
        ]
    require(next(lines, None) is None, "trailing frame")


def compare(samples):
    names = list(cases)
    counts = [[Counter() for _ in range(3)] for _ in names]
    mismatch = [0, 0]
    total = ties = 0
    for block in samples:
        require(len(block) == 4, "missing traversal")
        total += 1
        for i, stream in enumerate(block):
            require(len(stream) == 3, "short stream")
            for slot, (state, boundaries) in enumerate(stream):
                require(type(state) is int and 0 <= state < 9, "invalid joint state")
                require(
                    type(boundaries) is int and 0 <= boundaries <= 2,
                    "invalid tie count",
                )
                counts[i][slot][state] += 1
                ties += boundaries
        for i in (0, 2):
            mismatch[i // 2] += block[i] != block[i + 1]
    require(total == N, "incomplete blocks")
    result = []
    for i in (0, 2):
        for slot in range(3):
            for state in range(9):
                a, b = [counts[j][slot][state] for j in (i, i + 1)]
                effect = (a - b) / N
                result.append(
                    dict(
                        names=names[i : i + 2],
                        slot=slot + 1,
                        state=state,
                        counts=[a, b],
                        effect=effect,
                        inside=abs(effect) + RADIUS < MARGIN,
                    )
                )
    require(len(result) == EFFECTS, "missing contrast")
    return dict(
        blocks=total,
        frames=total * 12,
        boundaryTies=ties,
        discordant=mismatch,
        radius=RADIUS,
        margin=MARGIN,
        powerAtZero=plan(),
        comparisons=result,
        equivalent=all(c["inside"] for c in result),
    )


def controls():
    rejected = 0

    def reject(fn, *args):
        nonlocal rejected
        try:
            fn(*args)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError("corruption accepted")

    a, b, c = (1, 0, 0), (0, 0, 0), (0, 0, 1.5)
    for end, expected in [
        ((-1, 0, 1.5), (0, False)),
        ((0, 1, 1.5), (1, False)),
        ((0, -1, 1.5), (2, False)),
        ((1, 0, 1.5), (2, True)),
    ]:
        require(sector(a, b, c, end) == expected, "signed projection")
        require(sector(end, c, b, a) == expected, "reversed traversal")
    reject(sector, b, b, c, a)
    reject(sector, a, b, b, a)

    def synthetic(name, seed, slot):
        path = cases[name]
        # A right-angle zigzag. Both pairs of end groups are opposite.
        positions = [(1, 0, 0), (0, 0, 0), (0, 0, 1.5), (-1.5, 0, 1.5), (-1.5, 0, 3)]
        f = [slot, seed, name]
        for i in range(5):
            j = path.index(i)
            f.extend([17 if j == 4 and "Cl" in name else 6, *positions[j]])
        f.extend(
            int(abs(path.index(i) - path.index(j)) == 1)
            for i, j in combinations(range(5), 2)
        )
        return " ".join(map(str, f))

    raw = [synthetic(n, 1, s) for n in cases for s in range(1, 4)]

    def parse(lines):
        return list(rows(iter(lines), [1]))

    block = parse(raw)[0]
    require(all(x == (0, 0) for stream in block for x in stream), "synthetic dihedrals")
    reject(parse, raw[:-1])
    reject(parse, raw + raw[:1])
    reject(parse, raw[1:] + raw[:1])
    for i, bad in [(0, "3"), (1, "2"), (2, "bad"), (3, "8"), (4, "nan"), (23, "2")]:
        f = raw[0].split()
        f[i] = bad
        reject(parse, [" ".join(f), *raw[1:]])
    reject(parse, ["1 1 CCCCC exhausted", *raw[1:]])

    # Preserve the one-rotor marginals while changing the joint distribution.
    def stream(s):
        return [(s, 0)] * 3

    unchanged = [[stream(0)] * 4, [stream(4)] * 4] * (N // 2)
    require(compare(unchanged)["equivalent"], "matched control")
    altered = [
        [stream(0), stream(1), stream(0), stream(0)],
        [stream(4), stream(3), stream(4), stream(4)],
    ] * (N // 2)
    require(not compare(altered)["equivalent"], "joint shift accepted")
    reject(compare, unchanged[:-1])
    limit = math.ceil(N * (MARGIN - RADIUS)) - 1
    for k in (limit, limit + 1):
        changed = [altered[0]] * k + [unchanged[0]] * (N - k)
        require(compare(changed)["equivalent"] == (k == limit), "decision boundary")
    return dict(rejected=rejected, largestAcceptedCount=limit, jointShiftRejected=True)


def binding():
    info = powered.binding()
    info.update(
        probe=sha(probe),
        comparator=sha(__file__),
        first=sha(powered.__file__),
        transitions=sha(transitions.__file__),
    )
    return info


def inspect():
    first = local / "two-rotors-1.txt"
    require(sha(first) == sha(local / "two-rotors-2.txt"), "replay drift")
    with first.open() as f:
        return dict(raw=sha(first), controls=controls(), **compare(rows(f, seeds)))


def main():
    report = local / "two-rotors.json"
    report.unlink(missing_ok=True)
    inputs = binding()
    capture()
    result = inspect()
    require(binding() == inputs, "changed inputs")
    write(report, dict(**inputs, **result))
    print(result["frames"], "frames,", result["discordant"], "discordant streams")
    require(result["equivalent"], "outside development margin, see report")


if __name__ == "__main__":
    with (local / "two-rotors.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
