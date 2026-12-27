"""Paired torsion sampling over ten slots, including exhausted streams."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import math
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

import powered
import transitions
import two_rotors
from common import Path, jar, local, require, run, sha, write

PROBE = Path("validation/ensembles/ReturnDepthProbe.java")
MODES = (2, 3)
SLOTS = 10
EXHAUSTED = 9
N = 12288
MARGIN = 0.10
EFFECTS = 400
RADIUS = math.sqrt(2 * math.log(2 * EFFECTS / 0.01) / N)
SEEDS = tuple(
    int.from_bytes(hashlib.sha256(f"ocl-return-depth-v1/{i}".encode()).digest()[:6], "big")
    for i in range(N)
)


def plan():
    require(len(set(SEEDS)) == N and 0 not in SEEDS, "seed schedule")
    for prior in (powered.seeds, transitions.seeds, two_rotors.seeds):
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
                os.pathsep.join([build, str(jar)]), "ReturnDepthProbe", *two_rotors.cases,
                input="".join(f"{s}\n" for s in SEEDS[start:start+256]).encode(),
                stdout=PIPE, timeout=2400,
            ).stdout

        for attempt, workers in enumerate((8, 12), 1):
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"return-depth-{attempt}.txt").open("wb") as out:
                    for rows in pool.map(shard, range(0, N, 256)):
                        out.write(rows)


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
            result.append(two_rotors.frame(row, slot, seed, name))
    return result


def inside(delta):
    return abs(delta) / N + RADIUS < MARGIN


def inspect(lines):
    names = list(two_rotors.cases)
    bins = Counter()
    mismatch = Counter()
    ties = 0
    for seed in SEEDS:
        for mode in MODES:
            for index in (0, 2):
                a, b = names[index:index+2]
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
        for index in (0, 2):
            a, b = names[index:index+2]
            groups.append(dict(mode=mode, names=[a, b], discordant=mismatch[mode, a]))
            for slot in range(1, SLOTS + 1):
                for state in range(EXHAUSTED + 1):
                    x, y = (bins[mode, name, slot, state] for name in (a, b))
                    cells.append(dict(mode=mode, names=[a, b], slot=slot, state=state,
                                      counts=[x, y], effect=(x-y)/N, inside=inside(x-y)))
    require(len(cells) == EFFECTS, "missing effect")
    exhausted = sum(sum(c["counts"]) for c in cells if c["state"] == EXHAUSTED)
    return dict(blocks=N, slots=N*80, frames=N*80-exhausted, exhausted=exhausted,
                margin=MARGIN, radius=RADIUS, powerAtZero=plan(), boundaryTies=ties,
                comparisons=cells, groups=groups, equivalent=all(c["inside"] for c in cells))


def binding():
    info = two_rotors.binding()
    info.update(probe=sha(PROBE), comparator=sha(__file__), rotors=sha(two_rotors.__file__))
    return info


def main():
    report = local / "return-depth.json"
    report.unlink(missing_ok=True)
    before = binding()
    capture()
    first = local / "return-depth-1.txt"
    checksum = sha(first)
    require(checksum == sha(local / "return-depth-2.txt"), "replay drift")
    with first.open() as data:
        result = inspect(data)
    require(sha(first) == checksum and binding() == before, "inputs changed")
    write(report, dict(**before, raw=checksum, **result))
    print(result["frames"], result["exhausted"], result["groups"])
    require(result["equivalent"], "outside development margin, see report")


if __name__ == "__main__":
    with (local / "return-depth.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
