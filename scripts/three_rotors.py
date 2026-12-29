"""Paired torsion sampling over 28 slots, including exhausted streams."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import math
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

import return_depth
from itertools import combinations

import powered
import transitions
import two_rotors
from common import Path, jar, local, require, run, sha, write

PROBE = Path("validation/ensembles/ThreeRotorProbe.java")
cases = {"CCCCCCl": tuple(range(6)), "ClCCCCC": tuple(reversed(range(6)))}
MODES = (2, 4)
SLOTS = 28
EXHAUSTED = 27
N = 12288
MARGIN = 0.10
EFFECTS = 1568
RADIUS = math.sqrt(2 * math.log(2 * EFFECTS / 0.01) / N)
SEEDS = tuple(
    int.from_bytes(hashlib.sha256(f"ocl-three-rotors-v1/{i}".encode()).digest()[:6], "big")
    for i in range(N)
)


def plan():
    require(len(set(SEEDS)) == N and 0 not in SEEDS, "seed schedule")
    for prior in (powered.seeds, transitions.seeds, two_rotors.seeds, return_depth.SEEDS):
        require(set(SEEDS).isdisjoint(prior), "reused seed")
    risk = 2 * EFFECTS * math.exp(-N * (MARGIN - RADIUS) ** 2 / 2)
    require(RADIUS < MARGIN and risk < 0.01, "power at zero")
    return 1 - risk


def capture():
    plan()
    with TemporaryDirectory() as build:
        run("javac", "-proc:none", "-cp", jar, "-d", build, PROBE, timeout=60)

        def shard(start):
            return run(
                "java", "-Xmx256m", "-XX:ActiveProcessorCount=2", "-cp",
                os.pathsep.join([build, str(jar)]), "ThreeRotorProbe", *cases,
                input="".join(f"{s}\n" for s in SEEDS[start:start+256]).encode(),
                stdout=PIPE, timeout=2400,
            ).stdout

        for attempt, workers in enumerate((4, 6), 1):
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"three-rotors-{attempt}.txt").open("wb") as out:
                    for rows in pool.map(shard, range(0, N, 256)):
                        out.write(rows)


def frame(line, slot, seed, name):
    f = line.split()
    require(
        len(f) == 42 and f[:3] == [str(slot), str(seed), name],
        "slot, order or early exhaustion",
    )
    path = cases[name]
    elements = [int(f[3 + 4 * i]) for i in path]
    require(elements == [6, 6, 6, 6, 6, 17], "atomic numbers")
    points = [tuple(map(float, f[4 + 4 * i : 7 + 4 * i])) for i in path]
    require(all(math.isfinite(x) for p in points for x in p), "nonfinite")
    for (i, j), value in zip(combinations(range(6), 2), f[27:], strict=True):
        adjacent = abs(path.index(i) - path.index(j)) == 1
        require(int(value) == int(adjacent), "connectivity")

    digits = [two_rotors.sector(*points[i:i + 4]) for i in range(3)]
    return sum(x * w for (x, _), w in zip(digits, (9, 3, 1))), sum(t for _, t in digits)


def stream(lines, seed, mode, name):
    result = []
    for slot in range(1, SLOTS + 1):
        prefix, _, row = next(lines, "").partition(" ")
        require(prefix == str(mode), "missing frame or strategy")
        if row.strip() == f"{slot} {seed} {name} exhausted":
            require(slot > 1, "missing first return")
            result.append((EXHAUSTED, 0))
        else:
            require(not result or result[-1][0] != EXHAUSTED, "pose after exhaustion")
            result.append(frame(row, slot, seed, name))
    require(result[-1][0] == EXHAUSTED, "too many returns")
    return result


def inside(delta):
    return abs(delta) / N + RADIUS < MARGIN


def inspect(lines):
    a, b = cases
    bins = Counter()
    mismatch = Counter()
    ties = 0
    for seed in SEEDS:
        for mode in MODES:
            x = stream(lines, seed, mode, a)
            y = stream(lines, seed, mode, b)
            mismatch[mode, a] += [s for s, _ in x] != [s for s, _ in y]
            for name, sequence in ((a, x), (b, y)):
                for slot, (state, tie) in enumerate(sequence, 1):
                    bins[mode, name, slot, state] += 1
                    ties += tie
    require(next(lines, None) is None, "trailing frame")
    cells = []
    groups = []
    for mode in MODES:
        groups.append(dict(mode=mode, names=[a, b], discordant=mismatch[mode, a]))
        for slot in range(1, SLOTS + 1):
            for state in range(EXHAUSTED + 1):
                x, y = (bins[mode, name, slot, state] for name in (a, b))
                cells.append(dict(mode=mode, names=[a, b], slot=slot, state=state,
                                  counts=[x, y], effect=(x-y)/N, inside=inside(x-y)))
    require(len(cells) == EFFECTS, "missing effect")
    exhausted = sum(sum(c["counts"]) for c in cells if c["state"] == EXHAUSTED)
    return dict(blocks=N, slots=N*112, frames=N*112-exhausted, exhausted=exhausted,
                margin=MARGIN, radius=RADIUS, powerAtZero=plan(), boundaryTies=ties,
                comparisons=cells, groups=groups, equivalent=all(c["inside"] for c in cells))


def binding():
    info = two_rotors.binding()
    info.update(depth=sha(return_depth.__file__), probe=sha(PROBE), comparator=sha(__file__), rotors=sha(two_rotors.__file__))
    return info


def main():
    report = local / "three-rotors.json"
    report.unlink(missing_ok=True)
    before = binding()
    capture()
    first = local / "three-rotors-1.txt"
    checksum = sha(first)
    require(checksum == sha(local / "three-rotors-2.txt"), "replay drift")
    with first.open() as data:
        result = inspect(data)
    require(sha(first) == checksum and binding() == before, "inputs changed")
    write(report, dict(**before, raw=checksum, **result))
    print(result["frames"], result["exhausted"], result["groups"])
    require(result["equivalent"], "outside development margin, see report")


if __name__ == "__main__":
    with (local / "three-rotors.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
