"""Exhaustive short traces for the docking energy Metropolis rule."""

from collections import Counter
import hashlib
import itertools
import math
import os
from tempfile import TemporaryDirectory

from common import Path, jar, local, output, require, run, sha, write
from pose_composition import Draws
import moves


PROBE = Path("validation/ensembles/PoseAcceptance.java")
LEVELS = (98.5, 99.999, 100.0, 100.5, 104.0)


def schedule(relax=False):
    levels = (96, 97.999, 98, 98.5, 104) if relax else LEVELS
    paths = [()] + list(itertools.product(levels, repeat=5))
    seeds = [int.from_bytes(hashlib.sha256(f"ocl-wells-v1/{int(relax)}/{i}".encode()).digest()[:6], "big")
             for i in range(len(paths))]
    require(len(set(seeds)) == len(paths) and min(seeds) > 0, "seed collision")
    return [(seed, (100.0,) + path + ((1100.0,) if relax and path else ()))
            for seed, path in zip(seeds, paths)]


def expected(seed, energies, relax=False):
    draws = Draws(seed)
    current = best = 0
    counts = Counter()
    events = [str(seed)] if relax else [str(seed)] + ["F0"] * 3
    values = [energies[0]]
    tags = ["0m" if relax else "0"]
    for step, energy in enumerate(energies[1:], start=1):
        events.append(f"P{tags[current]}")
        # A stationary well has zero gradient. L-BFGS samples it twice.
        initial = energy + (2 if relax else 0)
        optimize = initial < 100.0
        if relax:
            tags.append(str(step) + ("m" if optimize else "u"))
        else:
            tags.append(str(step))
            events.extend([f"F{step}"] * (4 if optimize else 1))
        values.append(energy if optimize else initial)
        counts["optimized" if optimize else "skipped"] += 1
        delta = values[step] - values[current]
        if delta < 0:
            counts["downhill"] += 1
            current = step
        else:
            # Work in log probability space, using one draw for ties too.
            u = draws.uniform()
            if u == 0 or delta < -1.2 * math.log(u):
                counts["tie" if delta == 0 else "acceptedUphill"] += 1
                current = step
            else:
                counts["rejected"] += 1
                if not relax:
                    events.append(f"S{current}")
        if values[current] < values[best]:
            best = current
    if current != best:
        counts["restoredEarlierBest"] += 1
    if not relax:
        events.append(f"S{best}")
    events.extend([f"C{tags[best]}", f"R{tags[best]}", str(1000.0 + best)])
    return events, draws.uniform(), counts


def check(schedule, rows, relax=False):
    require(len(rows) == len(schedule), "trace count")
    totals = Counter()
    for row, (seed, levels) in zip(rows, schedule):
        received = row.split()
        events, next_draw, counts = expected(seed, levels, relax)
        require(received[:-1] == events, f"wrong events at {seed}")
        require(float(received[-1]) == next_draw, f"wrong draw at {seed}")
        totals.update(counts)
    return dict(sorted(totals.items()))


def study(probe=PROBE, candidate=jar, relax=False):
    cases = schedule(relax)
    data = "".join(" ".join(map(str, (seed, *levels))) + "\n" for seed, levels in cases)
    with TemporaryDirectory() as folder:
        run("javac", "-proc:none", "-cp", candidate, "-d", folder, moves.probe, probe)
        raw = []
        for mode in ("-ea", "-da"):
            result = output("java", mode, "-XX:ActiveProcessorCount=2", "-Xmx512m",
                            "-cp", os.pathsep.join([folder, str(candidate)]),
                            "PoseAcceptance", *(["relax"] if relax else []), input=data, timeout=120)
            totals = check(cases, result.splitlines(), relax)
            raw.append(result)
        require(raw[0] == raw[1], "assertion dependence")
    return dict(jar=sha(candidate), probe=sha(probe), fixture=sha(moves.probe),
                traces=len(cases), counts=totals, sha256=hashlib.sha256(raw[0].encode()).hexdigest())


if __name__ == "__main__":
    report = dict(stationary=study(), quadratic=study(relax=True))
    write(local / "pose-acceptance.json", report)
    print(report)
