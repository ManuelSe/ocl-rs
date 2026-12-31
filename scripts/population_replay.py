"""Read-only audit of returned conformers and the original paired population files."""

from hashlib import sha256
from itertools import groupby
from math import atan2, cos, dist, isfinite, log, pi, sqrt
from pathlib import Path

from common import dump, jar, loads, local, lock, require, sha
import populations

MANIFEST = Path("reports/populations.json")
MODES = ("population", "stress", "holdout")
FIELDS = {"id", "seed", "ordinal", "raw", "relaxed", "initialEnergy", "finalEnergy"}
MASK = (1 << 64) - 1


def seeds(start, n):
    """SplittableRandom(start).nextLong() with Java's unsigned shifts and signed result."""
    for i in range(1, n + 1):
        x = (start + i * 0x9E3779B97F4A7C15) & MASK
        x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
        x ^= x >> 31
        yield x if x < 1 << 63 else x - (1 << 64)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def torsion(points, i=0, j=1, k=2, l=3):
    """Signed angle from the projected first arm to the projected final arm."""
    arm = sub(points[i], points[j])
    axis = sub(points[k], points[j])
    other = sub(points[l], points[k])
    norm2 = dot(axis, axis)
    require(isfinite(norm2) and norm2 > 0, "collapsed axis")
    x = dot(arm, other) - dot(arm, axis) * dot(other, axis) / norm2
    y = dot(axis, cross(arm, other)) / sqrt(norm2)
    require(isfinite(x) and isfinite(y) and (x != 0 or y != 0), "undefined torsion")
    return atan2(y, x)


def basin(points):
    angle = torsion(points)
    # Open staggered intervals avoid round-off from evaluating cos(3*pi/2).
    if abs(angle) > 5 * pi / 6:
        return 0
    require(pi / 6 < abs(angle) < pi / 2, "eclipsed butane")
    return 1 if angle > 0 else 2


def geometry(name, xyz):
    points = list(zip(*[iter(xyz)] * 3, strict=True))
    if name == "butane":
        return basin(points)
    if name in ("E-pentene", "Z-pentene"):
        side = 1 if name == "Z-pentene" else -1
        require(side * cos(torsion(points)) > 0.9, "alkene configuration")
    if name in ("alcohol-a", "alcohol-b"):
        # H atoms follow the five heavy atoms. The stereocentre carries one H.
        hydrogens = [p for p in points[5:] if 0.8 < dist(points[1], p) < 1.25]
        require(len(hydrogens) == 1, "central H")
        a, b, d = (sub(points[j], hydrogens[0]) for j in (0, 2, 3))
        sign = 1 if name == "alcohol-a" else -1
        volume = dot(d, cross(a, b))
        require(isfinite(volume) and sign * volume > 0.6, "alcohol configuration")
        methyl, oxygen = (cos(torsion(points, i, 1, 3, 4)) for i in (0, 2))
        return methyl, oxygen


def rotamer(projections):
    methyl, oxygen = projections
    require(all(x < -0.8 or x > 0 for x in projections) and max(projections) > 0, "alcohol rotamer")
    return "methyl" if methyl < 0 else "oxygen" if oxygen < 0 else "hydrogen"


def check_stream(name, frames):
    states = {}
    found = set()
    for f in frames:
        raw = geometry(name, f["raw"])
        relaxed = geometry(name, f["relaxed"])
        if name == "butane":
            require(raw == relaxed and raw not in states, "butane stream")
            states[raw] = f["finalEnergy"]
        if name in ("alcohol-a", "alcohol-b"):
            found.add(rotamer(relaxed))
    if name == "butane":
        require(
            len(states) == 3
            and states[0] < min(states[1], states[2])
            and abs(states[1] - states[2]) <= 0.001,
            "butane ordering",
        )
    if name in ("alcohol-a", "alcohol-b"):
        require(len(found) == 3, "missing rotamer")


def first_returns(draws, histogram):
    require(
        type(histogram) is list and len(histogram) == 3 and all(type(x) is int for x in histogram),
        "histogram type",
    )
    counts = [0, 0, 0]
    for draw, seed in zip(draws, seeds(20261220, 1024), strict=True):
        require(type(draw) is list and len(draw) == 3 and draw[0] == seed, "first-return seed")
        require(populations.seed_ok(draw[0]) and type(draw[1]) is int, "draw types")
        require(type(draw[2]) is list, "draw coordinates")
        actual = geometry("butane", draw[2])
        require(actual == draw[1], "first-return basin")
        counts[actual] += 1
    require(counts == histogram, "geometric histogram")
    radius = sqrt(log(6 / 0.01) / (2 * 1024))
    require(all(abs(n / 1024 - 1 / 3) + radius < 0.125 for n in counts), "first-return balance")


def inspect(rows, mode):
    frames = rows[:-1025] if mode == "population" else rows
    for frame in frames:
        require(type(frame) is dict and frame.keys() == FIELDS, "frame fields")
        require(populations.seed_ok(frame["seed"]), "frame seed")
        require(type(frame["raw"]) is list and type(frame["relaxed"]) is list, "coordinate arrays")
        require(
            all(
                type(frame[k]) in (int, float) and isfinite(frame[k])
                for k in ("initialEnergy", "finalEnergy")
            ),
            "energy type",
        )
    # Preserve the original completeness, coordinate and descent checks.
    summary = populations.inspect(rows, mode)
    streams = []
    for (name, seed), stream in groupby(frames, key=lambda row: (row["id"], row["seed"])):
        streams.append((name, seed))
        check_stream(name, stream)
    if mode == "population":
        first_returns(rows[-1025:-1], rows[-1])
        sequence = [r[0] for r in rows[-1025:-1]]
        require(not set(sequence).intersection((7, 53, 212)), "short-panel overlap")
    else:
        sequence = list(dict.fromkeys(seed for _, seed in streams))
        expected = seeds(20261222 if mode == "stress" else 20261223, 64)
        require(sequence == list(expected), "seed schedule")
    return summary


def replay(folder=local):
    """Compare against the version-controlled aggregate without issuing new receipts."""
    manifest = MANIFEST.read_bytes()
    expected = loads(manifest)
    observed = dict(
        pin=lock["sha"], jar=sha(jar), suite=sha(populations.suite), probe=sha(populations.probe)
    )
    require(folder.is_dir() and not folder.is_symlink(), "capture folder")
    previous = set()
    for mode in MODES:
        paths = [folder / f"{mode}-{i}.jsonl" for i in (1, 2)]
        require(all(p.is_file() and not p.is_symlink() for p in paths), "missing or linked capture")
        require(not paths[0].samefile(paths[1]), "aliased copies")
        data = paths[0].read_bytes()
        require(data == paths[1].read_bytes(), "capture mismatch")
        digest = sha256(data).hexdigest()
        require(digest == expected[mode]["sha256"], "changed " + mode + " bytes")
        rows = [loads(line) for line in data.splitlines()]
        observed[mode] = dict(
            sha256=digest, **inspect(rows, mode), rejected=populations.challenge(rows, mode)
        )
        used = {r["seed"] for r in rows if isinstance(r, dict)}
        if mode == "population":
            used.update(r[0] for r in rows[-1025:-1])
        require(not used.intersection(previous), "reused seeds")
        previous.update(used)
    require(dump(observed) == dump(expected), "changed summary or inputs")
    return dict(
        manifest=sha256(manifest).hexdigest(),
        replay=sha(__file__),
        reader=sha(populations.__file__),
        observed=observed,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=local)
    print(dump(replay(parser.parse_args().folder)))
