"""Prespecified unrestricted first moves for explicit pentane, development data only."""

from collections import Counter
import fcntl
import hashlib
import math
import os
from tempfile import TemporaryDirectory

import moves
from common import Path, jar, local, require, run, sha, write

PROBE = Path("validation/ensembles/FlexibleMoveProbe.java")
CONTACT = Path("validation/ensembles/FlexibleContactProbe.java")
N, TESTS, MARGIN = 32768, 14, 0.023
RADIUS = math.sqrt(math.log(2 * TESTS / 0.01) / (2 * N))
SEEDS = [
    int.from_bytes(
        hashlib.sha256(f"ocl-flexible-moves-v1/{i}".encode()).digest()[:6], "big"
    )
    for i in range(N)
]


def plan():
    independent = set(SEEDS)
    require(
        len(SEEDS) == len(independent) == N and 0 not in independent, "invalid seeds"
    )
    for study in (moves, moves.powered, moves.transitions, moves.two_rotors):
        require(independent.isdisjoint(study.seeds), "reused seed block")
    risk = 2 * TESTS * math.exp(-2 * N * (MARGIN - RADIUS) ** 2)
    require(RADIUS < MARGIN and risk < 0.01, "insufficient power")
    return 1 - risk


def binding():
    return dict(
        **moves.binding(),
        flexibleProbe=sha(PROBE),
        flexibleComparator=sha(__file__),
        contactProbe=sha(CONTACT),
    )


def capture():
    plan()
    with TemporaryDirectory() as build:
        run(
            "javac",
            "-proc:none",
            "-cp",
            jar,
            "-d",
            build,
            moves.probe,
            PROBE,
            timeout=60,
        )
        for attempt, chunk in enumerate((N, 11003), 1):
            with (local / f"flexible-moves-{attempt}.txt").open("wb") as out:
                for start in range(0, N, chunk):
                    lines = [
                        f"{SEEDS[i]} {(-1)**i}\n"
                        for i in range(start, min(N, start + chunk))
                    ]
                    run(
                        "java",
                        "-ea",
                        "-XX:ActiveProcessorCount=2",
                        "-Xmx384m",
                        "-cp",
                        os.pathsep.join([build, str(jar)]),
                        "FlexibleMoveProbe",
                        input="".join(lines).encode(),
                        stdout=out,
                        timeout=900,
                    )


CC = 1.54 / math.sqrt(3)
GYRATION = CC * math.sqrt(22 / 5 - (6 / 5) ** 2)
# Each row gives the carbon and its remaining tetrahedral directions, in site order.
SITES = [
    ((-2, -2, 0), [(-1, -1, 1), (-1, 1, -1), (1, -1, -1)]),
    ((-1, -1, 1), [(-1, 1, 1), (1, -1, 1)]),
    ((0, 0, 0), [(1, -1, -1), (1, 1, 1)]),
    ((-1, 1, -1), [(-1, -1, -1), (1, 1, -1)]),
    ((-2, 2, 0), [(-1, -1, 1), (-1, 1, -1), (1, 1, 1)]),
]


def reference(sign):
    ch = 1.09 / math.sqrt(3)
    carbon = [(x * CC, y * CC, sign * z * CC) for (x, y, z), _ in SITES]
    hydrogen = [
        (a + ch * x, b + ch * y, c + sign * ch * z)
        for (a, b, c), (_, hydrogens) in zip(carbon, SITES)
        for x, y, z in hydrogens
    ]
    return carbon + hydrogen


def torsion(points, rotor, delta):
    # The central carbon at the origin lies on both axes. The fixed pivot
    # is excluded from the sites that actually move on the ethyl side.
    indices = ((0, 5, 6, 7, 8, 9), (4, 12, 13, 14, 15, 16))[rotor]
    spin = [-x * delta / 1.54 for x in points[1 + 2 * rotor]]
    expected = points.copy()
    for i, site in zip(
        indices, moves.transform([points[i] for i in indices], (0, 0, 0), spin)
    ):
        expected[i] = site
    return expected


def rigid(points, shift, spin):
    center = [sum(col) / len(points) for col in zip(*points)]
    centered = [[x - c for x, c in zip(site, center)] for site in points]
    return list(moves.transform(centered, [t + c for t, c in zip(shift, center)], spin))


def score(points):
    return sum(moves.pair(math.dist(p, (5, 0, 0))) for p in points[:5])


def row(raw, index):
    fields = raw.split()
    sign = (-1) ** index
    require(
        len(fields) == 70 and fields[:2] == [str(SEEDS[index]), str(sign)], "move key"
    )
    values = list(map(float, fields[2:]))
    require(all(map(math.isfinite, values)), "nonfinite move")
    initial = values[:8]
    require(
        not any(initial[:6])
        and all(abs(a + sign * math.pi / 3) < 1e-12 for a in initial[6:]),
        "initial pose",
    )
    shift, spin = values[8:11], values[11:14]
    changes = [i for i in range(2) if values[14 + i] != initial[6 + i]]
    require(bool(any(shift)) + bool(any(spin)) + len(changes) <= 1, "mixed moves")
    points = reference(sign)
    below = False
    if changes:
        rotor = changes[0]
        start = initial[6 + rotor]
        end = values[14 + rotor]
        delta = math.remainder(end - start, math.tau)
        require(-math.pi < delta < math.pi and delta != 0, "invalid increment")
        proposed = start + delta
        labels = ["torsion", f"rotor{rotor}.quarter{int(2*(delta/math.pi+1))}"]
        if proposed > math.pi:
            labels.append("upper")
        elif proposed < -math.pi:
            labels.append("lower")
        below = end < -math.pi
        require(min(0, start) - math.pi <= end <= math.pi, "outside torsion chart")
        expected = torsion(points, rotor, delta)
    else:
        if any(shift):
            require(math.hypot(*shift) <= 2, "translation range")
            labels = ["translation"]
        elif any(spin):
            require(1e-4 < math.hypot(*spin) <= 2 / GYRATION, "rotation range")
            labels = ["rotation"]
        else:
            labels = ["idle"]
        expected = rigid(points, shift, spin)
    error = max(
        math.dist(p, values[16 + 3 * i : 19 + 3 * i]) for i, p in enumerate(expected)
    )
    energy = abs(values[-1] - score(expected))
    require(error <= 1e-9, f"geometry in block {index}: {error}")
    require(energy <= 1e-9, f"PLP in block {index}: {energy}")
    return labels, error, energy, below


def targets():
    idle = (1e-4 * GYRATION / 2) ** 3 / 3
    result = dict(
        translation=1 / 3,
        rotation=1 / 3 - idle,
        idle=idle,
        torsion=1 / 3,
        lower=1 / 36,
        upper=1 / 36,
    )
    for rotor in range(2):
        for quarter in range(4):
            result[f"rotor{rotor}.quarter{quarter}"] = 1 / 24
    require(len(result) == TESTS, "target count")
    return result


def assess(counts):
    expected = targets()
    require(counts.keys() == expected.keys(), "missing frequency")
    require(
        all(type(v) is int and 0 <= v <= N for v in counts.values()), "invalid count"
    )
    require(
        sum(counts[k] for k in ("translation", "rotation", "idle", "torsion")) == N,
        "branches",
    )
    require(
        sum(v for k, v in counts.items() if k.startswith("rotor")) == counts["torsion"],
        "rotors",
    )
    for key, quarter in (("lower", 0), ("upper", 3)):
        eligible = sum(counts[f"rotor{i}.quarter{quarter}"] for i in range(2))
        require(counts[key] <= eligible, "impossible crossing count")
    return {
        key: dict(
            count=counts[key],
            expected=p,
            difference=counts[key] / N - p,
            inside=abs(counts[key] / N - p) + RADIUS < MARGIN,
        )
        for key, p in expected.items()
    }


def contacts():
    points = reference(1)

    def facing(sites):
        return [(-x, -y, z) for x, y, z in sites]

    data = " ".join(str(x) for p in facing(points) for x in p)
    with TemporaryDirectory() as build:
        run(
            "javac",
            "-proc:none",
            "-cp",
            jar,
            "-d",
            build,
            moves.probe,
            CONTACT,
            timeout=60,
        )
        raw = run(
            "java",
            "-ea",
            "-XX:ActiveProcessorCount=2",
            "-cp",
            os.pathsep.join([build, str(jar)]),
            "FlexibleContactProbe",
            text=True,
            input=data,
            capture_output=True,
            timeout=60,
        ).stdout
    values = list(map(float, raw.split()))
    expected = [
        score(facing(torsion(points, rotor, turn * math.pi / 2)))
        for rotor in range(2)
        for turn in (0, -1, 1)
    ]
    require(
        len(values) == 6 and all(abs(x - y) <= 1e-9 for x, y in zip(values, expected)),
        "torsion contact sensitivity",
    )
    require(
        all(abs(values[i] - values[0]) > 0.1 for i in (1, 2, 4, 5)),
        "unchanged contacts",
    )
    return values


def controls():
    # Independent exact 120-degree rotations about axes (1,1,-1) and (1,-1,1).
    # In Cartesian coordinates each is a signed permutation.
    initial = -math.pi / 3
    bad = []
    for rotor in (0, 1):
        points = reference(1)
        for i in [0, 5, 6, 7, 8, 9] if rotor == 0 else [4, 12, 13, 14, 15, 16]:
            x, y, z = points[i]
            points[i] = (y, -z, -x) if rotor == 0 else (-y, -z, x)
        state = [0] * 6 + [initial, initial]
        sample = [SEEDS[0], 1, *state, *state, *(v for p in points for v in p), -0.2]
        sample[16 + rotor] = -initial
        require(
            f"rotor{rotor}.quarter3" in row(" ".join(map(str, sample)), 0)[0],
            "known turn",
        )
        for i, value in (
            (0, SEEDS[1]),
            (1, -1),
            (2, 1),
            (9, 0),
            (10, 0.1),
            (16 + rotor, -math.pi),
            (17 - rotor, 0),
            (16 + rotor, 5 * math.pi / 3),
            (33, sample[33] + 0.001),
            (49, math.nan),
            (-1, 0.0),
        ):
            changed = sample.copy()
            changed[i] = value
            bad.append(changed)
        wrong = sample.copy()
        wrong[16], wrong[17] = wrong[17], wrong[16]
        bad.extend((wrong, sample[:-1], sample + [0]))
    for sample in bad:
        try:
            row(" ".join(map(str, sample)), 0)
        except ValueError:
            continue
        raise AssertionError("invalid pose accepted")
    counts = {k: round(p * N) for k, p in targets().items()}
    counts["torsion"] = sum(n for key, n in counts.items() if key.startswith("rotor"))
    counts["rotation"] = N - counts["torsion"] - counts["translation"]
    require(all(v["inside"] for v in assess(counts).values()), "balanced counts")
    delta = round(0.028 * N)
    counts["rotor0.quarter1"] += delta
    counts["rotor0.quarter2"] -= delta
    require(
        {k for k, v in assess(counts).items() if not v["inside"]}
        == {"rotor0.quarter1", "rotor0.quarter2"},
        "quarter bias",
    )
    return dict(invalidRejected=len(bad), angularBiasRejected=True)


def inspect():
    first = local / "flexible-moves-1.txt"
    raw = sha(first)
    require(raw == sha(local / "flexible-moves-2.txt"), "replay drift")
    counts = Counter(dict.fromkeys(targets(), 0))
    distance = energy = 0.0
    below = 0
    with first.open() as stream:
        for index in range(N):
            labels, d, e, outside = row(next(stream, ""), index)
            counts.update(labels)
            distance = max(distance, d)
            energy = max(energy, e)
            below += outside
        require(next(stream, None) is None, "extra move")
    checks = assess(counts)
    return dict(
        raw=raw,
        blocks=N,
        radius=RADIUS,
        margin=MARGIN,
        powerAtZero=plan(),
        maxDistanceError=distance,
        maxScoreError=energy,
        belowMinusPi=below,
        comparisons=checks,
        insideScreen=all(v["inside"] for v in checks.values()),
    )


def main():
    path = local / "flexible-moves.json"
    path.unlink(missing_ok=True)
    initial = binding()
    tests = controls()
    sensitivity = contacts()
    capture()
    result = inspect()
    require(initial == binding(), "changed inputs")
    write(path, dict(**initial, controls=tests, contacts=sensitivity, **result))
    print(result["blocks"], "blocks,", TESTS, "comparisons")
    require(result["insideScreen"], "outside development margin")


if __name__ == "__main__":
    local.mkdir(exist_ok=True, parents=True)
    with (local / "flexible-moves.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
