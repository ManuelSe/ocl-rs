"""Seeded rigid proposals, torsion choices, PLP contacts and similarity acceptance."""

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

probe = Path("validation/ensembles/MoveProbe.java")
N, TESTS, MARGIN = 65536, 36, 0.02
RADIUS = math.sqrt(math.log(2 * TESTS / 0.01) / (2 * N))
seeds = [
    int.from_bytes(hashlib.sha256(f"ocl-moves-v1/{i}".encode()).digest()[:6], "big")
    for i in range(N)
]


def plan():
    require(len(set(seeds)) == N and 0 not in seeds, "invalid schedule")
    require(
        set(seeds).isdisjoint(powered.seeds + transitions.seeds + two_rotors.seeds),
        "reused block",
    )
    risk = 2 * TESTS * math.exp(-2 * N * (MARGIN - RADIUS) ** 2)
    require(RADIUS < MARGIN and risk < 0.01, "insufficient power")
    return 1 - risk


def capture():
    plan()
    with TemporaryDirectory() as build:
        run("javac", "-proc:none", "-cp", jar, "-d", build, probe, timeout=60)

        def shard(group):
            return run(
                "java",
                "-ea",
                "-Xmx384m",
                "-XX:ActiveProcessorCount=2",
                "-cp",
                os.pathsep.join([build, str(jar)]),
                "MoveProbe",
                input="".join(f"{seed}\n" for seed in group).encode(),
                stdout=PIPE,
                timeout=900,
            ).stdout

        for attempt, workers in enumerate((2, 3), 1):
            size = N // (workers + 2)
            groups = [seeds[i : i + size] for i in range(0, N, size)]
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"moves-{attempt}.txt").open("wb") as out:
                    for chunk in pool.map(shard, groups):
                        out.write(chunk)


def probabilities():
    tiny = (1e-4 * 0.77 / 2) ** 3 / 3
    targets = {"idle": 1 / 3 + tiny, "accept": math.exp(-1)}
    for label, loss in (("translation", 0), ("rotation", tiny)):
        targets[label] = 1 / 3 - loss
        for octant in range(8):
            targets[f"{label}.octant{octant}"] = targets[label] / 8
        for shell in range(4):
            targets[f"{label}.shell{shell}"] = 1 / 12 - (loss if shell == 0 else 0)
    for bond in range(2):
        for quarter in range(4):
            targets[f"torsion{bond}.quarter{quarter}"] = 1 / 8
    require(len(targets) == TESTS, "test count")
    return targets


def reference():
    carbon = [(0, -0.77, 0), (0, 0.77, 0)]
    # The two terminal hydrogen triangles are offset by 60 degrees.
    radius = 1.09 * math.sqrt(8 / 9)
    pattern = [
        (1, 0),
        (-0.5, math.sqrt(0.75)),
        (-0.5, -math.sqrt(0.75)),
        (0.5, math.sqrt(0.75)),
        (-1, 0),
        (0.5, -math.sqrt(0.75)),
    ]
    return carbon + [
        (x * radius, (-1 if j < 3 else 1) * (0.77 + 1.09 / 3), z * radius)
        for j, (x, z) in enumerate(pattern)
    ]


def transform(points, shift, spin):
    angle = math.hypot(*spin)
    unit = [x / angle if angle else 0 for x in spin]
    c, s = math.cos(angle), math.sin(angle)
    for point in points:
        parallel = sum(x * y for x, y in zip(point, unit))
        cross = [
            unit[i - 2] * point[i - 1] - unit[i - 1] * point[i - 2] for i in range(3)
        ]
        yield tuple(
            shift[i] + c * point[i] + s * cross[i] + (1 - c) * parallel * unit[i]
            for i in range(3)
        )


def pair(distance):
    if distance < 3.4:
        return 20 * (1 - distance / 3.4)
    if distance < 3.6:
        return -2 * (distance - 3.4)
    if distance <= 4.5:
        return -0.4
    return -0.4 * max(5.5 - distance, 0)


def row(raw, seed, points):
    fields = raw.split()
    require(len(fields) == 35 and fields[0] == str(seed), "missing or reordered move")
    require(fields[-1] in ("0", "1"), "accept flag")
    data = list(map(float, fields[1:-1]))
    require(all(map(math.isfinite, data)), "nonfinite data")
    shift, spin = data[:3], data[3:6]
    plp, left, right = data[-3:]
    require(not (any(shift) and any(spin)), "mixed move")
    labels = []
    if any(shift) or any(spin):
        name, vec, scale = (
            ("translation", shift, 0.5) if any(shift) else ("rotation", spin, 0.77 / 2)
        )
        r = scale * math.hypot(*vec)
        require(0 < r < 1, "outside proposal ball")
        if name == "rotation":
            require(math.hypot(*spin) > 1e-4, "rotation in dead zone")
        octant = sum(1 << i for i, x in enumerate(vec) if x < 0)
        shell = int(4 * r**3)
        labels.extend([name, f"{name}.octant{octant}", f"{name}.shell{shell}"])
    else:
        labels.append("idle")
    require((left == 0) != (right == 0), "torsion selection")
    bond = int(right != 0)
    angle = left + right
    require(-math.pi < angle < math.pi, "torsion bounds")
    labels.append(f"torsion{bond}.quarter{int(2*(angle/math.pi+1))}")
    if fields[-1] == "1":
        labels.append("accept")
    expected = list(transform(points, shift, spin))
    error = max(
        math.dist(x, data[6 + 3 * i : 9 + 3 * i]) for i, x in enumerate(expected)
    )
    require(error <= 1e-9, f"geometry at {seed}: {error}")
    score = sum(pair(math.dist(x, (5, 0, 0))) for x in expected[:2])
    require(abs(plp - score) <= 1e-9, f"pair score at {seed}: {plp}, {score}")
    return labels, error, abs(plp - score)


def assess(counts):
    targets = probabilities()
    require(counts.keys() <= targets.keys(), "unexpected category")
    report = {}
    for key, p in targets.items():
        n = counts[key]
        require(type(n) is int and 0 <= n <= N, "bad frequency")
        error = n / N - p
        report[key] = dict(
            count=n, expected=p, difference=error, inside=abs(error) + RADIUS < MARGIN
        )
    return report


def inspect():
    first = local / "moves-1.txt"
    require(sha(first) == sha(local / "moves-2.txt"), "replay drift")
    counts = Counter()
    points = reference()
    distance = energy = 0
    with first.open() as f:
        for seed in seeds:
            labels, d, e = row(next(f, ""), seed, points)
            counts.update(labels)
            distance = max(distance, d)
            energy = max(energy, e)
        require(next(f, None) is None, "extra row")
    checks = assess(counts)
    return dict(
        blocks=N,
        raw=sha(first),
        radius=RADIUS,
        margin=MARGIN,
        powerAtZero=plan(),
        maxDistanceError=distance,
        maxScoreError=energy,
        comparisons=checks,
        equivalent=all(r["inside"] for r in checks.values()),
    )


def controls():
    points = reference()
    require(
        all(
            abs(pair(x) - y) < 1e-12
            for x, y in [
                (1.7, 10),
                (3.4, 0),
                (3.5, -0.2),
                (3.6, -0.4),
                (4.5, -0.4),
                (5, -0.2),
                (6, 0),
            ]
        ),
        "pair law",
    )
    # A 90 degree rotation around z maps (x,y,z) to (-y,x,z).
    turned = [(-y, x, z) for x, y, z in points]
    fields = [
        123,
        0,
        0,
        0,
        0,
        0,
        math.pi / 2,
        *[v for p in turned for v in p],
        -0.4,
        0,
        -1,
        1,
    ]

    def parse(values):
        return row(" ".join(map(str, values)), 123, points)[0]

    require(
        parse(fields)
        == [
            "rotation",
            "rotation.octant0",
            "rotation.shell0",
            "torsion1.quarter1",
            "accept",
        ],
        "wrong movement labels",
    )
    bad = [fields[:-1], fields + [0]]
    for idx, value in [
        (0, 456),
        (1, 1),
        (4, float("nan")),
        (6, -math.pi / 2),
        (6, 1e-6),
        (6, math.pi),
        (7, 0.71),
        (30, 0),
        (31, -0.3),
        (32, 1),
        (33, 0),
        (33, math.pi),
        (34, 2),
    ]:
        changed = fields.copy()
        changed[idx] = value
        bad.append(changed)
    for values in bad:
        try:
            parse(values)
        except ValueError:
            continue
        raise AssertionError("corruption accepted")
    targets = probabilities()
    counts = Counter({key: round(p * N) for key, p in targets.items()})
    require(all(c["inside"] for c in assess(counts).values()), "null rejected")
    # Change only the octant distribution. Retain branch and shell counts.
    delta = round(0.025 * N)
    counts["rotation.octant0"] += delta
    counts["rotation.octant1"] -= delta
    require(
        {k for k, v in assess(counts).items() if not v["inside"]}
        == {"rotation.octant0", "rotation.octant1"},
        "angular bias accepted",
    )
    limit = math.ceil(N * (targets["accept"] + MARGIN - RADIUS)) - 1
    for n in (limit, limit + 1):
        counts["accept"] = n
        require(
            assess(counts)["accept"]["inside"] == (n == limit), "acceptance boundary"
        )
    return dict(
        rejected=len(bad), largestAcceptedSuccesses=limit, octantBiasRejected=True
    )


def binding():
    info = powered.binding()
    info.update(
        probe=sha(probe),
        comparator=sha(__file__),
        first=sha(powered.__file__),
        transitions=sha(transitions.__file__),
        twoRotors=sha(two_rotors.__file__),
    )
    return info


def main():
    report = local / "moves.json"
    report.unlink(missing_ok=True)
    inputs = binding()
    checks = controls()
    capture()
    result = inspect()
    require(binding() == inputs, "changed inputs")
    write(report, dict(**inputs, controls=checks, **result))
    print(result["blocks"], "blocks,", TESTS, "proportion checks")
    require(result["equivalent"], "outside development margin, see report")


if __name__ == "__main__":
    with (local / "moves.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
