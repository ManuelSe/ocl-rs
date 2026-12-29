"""Eight-step pose paths on the explicit pentane development fixture."""

import hashlib
import math
import os
from tempfile import TemporaryDirectory

import flexible_moves as first
import moves
from common import Path, jar, local, require, run, sha, write

PROBE = Path("validation/ensembles/PosePathProbe.java")
N, STEPS, FAMILY, MARGIN = 16384, 8, 144, 0.036
PROB = (1 / 3, 1 / 3, 1 / 6, 1 / 6)
SEEDS = [
    int.from_bytes(hashlib.sha256(f"ocl-pose-path-v1/{i}".encode()).digest()[:6], "big")
    for i in range(N)
]
FILES = [local / f"pose-paths-{i}.txt" for i in (1, 2)]


def plan():
    require(len(set(SEEDS)) == N and min(SEEDS) > 0, "invalid seeds")
    require(set(SEEDS).isdisjoint(first.SEEDS + moves.seeds), "seed overlap")
    radius = math.sqrt(math.log(2 * FAMILY / 0.01) / (2 * N))
    power = 1 - 2 * FAMILY * math.exp(-2 * N * (MARGIN - radius) ** 2)
    require(radius < MARGIN and power > 0.99, "insufficient power")
    return radius, power


def capture():
    plan()
    with TemporaryDirectory() as folder:
        run("javac", "-proc:none", "-cp", jar, "-d", folder, moves.probe, first.PROBE, PROBE)
        for file, chunk in zip(FILES, [N, 5501]):
            with file.open("wb") as out:
                for start in range(0, N, chunk):
                    data = "".join(
                        f"{SEEDS[i]} {(-1)**i}\n" for i in range(start, min(N, start + chunk))
                    )
                    run("java", "-ea", "-XX:ActiveProcessorCount=2", "-Xmx384m",
                        "-cp", os.pathsep.join([folder, str(jar)]), "PosePathProbe",
                        input=data.encode(), stdout=out, timeout=900)
    require(sha(FILES[0]) == sha(FILES[1]), "different replays")


def geometry(sign, state):
    original = first.reference(sign)
    points = original
    for rotor in (0, 1):
        delta = math.remainder(state[6 + rotor] + sign * math.pi / 3, math.tau)
        points = first.torsion(points, rotor, delta)
    center = [sum(axis) / len(original) for axis in zip(*original)]
    centered = [[v - c for v, c in zip(p, center)] for p in points]
    shift = [u + v for u, v in zip(center, state[:3])]
    return list(moves.transform(centered, shift, state[3:6]))


def frame(line, index, step, previous):
    fields = line.split()
    sign = (-1) ** index
    require(len(fields) == 71 and fields[:3] == [str(SEEDS[index]), str(sign), str(step)],
            "missing or reordered frame")
    x = list(map(float, fields[3:]))
    require(all(map(math.isfinite, x)), "nonfinite")
    initial, state, xyz = x[:8], x[8:16], x[16:-1]
    require(not any(initial[:6]) and all(abs(a + sign * math.pi / 3) < 1e-12 for a in initial[6:]),
            "initial pose")
    if previous is None:
        previous = initial
    translation = math.dist(previous[:3], state[:3])
    require(translation <= 2 + 1e-12, "translation")
    changed = [translation > 0, previous[3:6] != state[3:6],
               previous[6] != state[6], previous[7] != state[7]]
    require(sum(changed) <= 1, "mixed move")
    kind = changed.index(True) if any(changed) else 1
    for rotor in (6, 7):
        if state[rotor] != previous[rotor]:
            delta = math.remainder(state[rotor] - previous[rotor], math.tau)
            require(0 < abs(delta) < math.pi, "torsion")
    expected = geometry(sign, state)
    error = max(math.dist(p, xyz[3*i:3*i+3]) for i, p in enumerate(expected))
    energy = abs(x[-1] - first.score(expected))
    require(error <= 1e-9 and energy <= 1e-9, f"block {index} step {step} errors {error} {energy}")
    return state, kind, not any(changed), error, energy


def assess(slots, pairs):
    radius, power = plan()
    require(len(slots) == STEPS and len(pairs) == STEPS - 1, "wrong endpoint count")
    tests = []
    for name, rows, probs in [
        ("slot", slots, PROB), ("pair", pairs, [p*q for p in PROB for q in PROB])
    ]:
        for t, row in enumerate(rows):
            require(len(row) == len(probs) and sum(row) == N
                    and all(type(n) is int and n >= 0 for n in row), "invalid counts")
            for k, (n, p) in enumerate(zip(row, probs)):
                bound = abs(n/N - p) + radius
                tests.append(dict(kind=name, start=t+1, category=k, bound=bound, passed=bound < MARGIN))
    require(len(tests) == FAMILY, "missing comparisons")
    return dict(radius=radius, power=power, margin=MARGIN, comparisons=tests,
                passed=all(x["passed"] for x in tests))


def inspect():
    raw = sha(FILES[0])
    require(raw == sha(FILES[1]), "different replays")
    slots = [[0]*4 for _ in range(STEPS)]
    pairs = [[0]*16 for _ in range(STEPS - 1)]
    idle = below = 0
    max_position = max_score = 0.0
    with FILES[0].open() as source:
        for i in range(N):
            previous = None
            last = None
            for t in range(STEPS):
                previous, kind, unchanged, error, energy = frame(source.readline(), i, t+1, previous)
                slots[t][kind] += 1
                if last is not None:
                    pairs[t-1][last*4+kind] += 1
                last = kind
                idle += unchanged
                below += sum(x < -math.pi for x in previous[6:])
                max_position = max(max_position, error)
                max_score = max(max_score, energy)
        require(not source.readline(), "extra frame")
    result = assess(slots, pairs)
    result.update(slots=slots, pairs=pairs, seeds=N, idle=idle, below=below,
                  max_position=max_position, max_score=max_score, sha256=raw,
                  inputs={p.name: sha(p) for p in [jar, PROBE, moves.probe, first.PROBE,
                          Path(__file__), Path(first.__file__), Path(moves.__file__)]})
    write(local / "pose-paths.json", result)
    require(result["passed"], "one or more transition bounds failed")
    return result


if __name__ == "__main__":
    capture()
    print(inspect()["sha256"])
