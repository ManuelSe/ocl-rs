"""Repeat returned-conformer panels in fresh JVMs and verify every stream."""

from collections import Counter
from itertools import groupby
from math import isfinite
from common import Path, jar, loads, local, lock, os, pilot, require, run, sha, write

probe = Path("validation/ensembles/PopulationProbe.java")
suite = pilot / "src/test/java/PopulationAuditTest.java"

# Heavy atoms plus explicit H from each structural formula, in panel order.
sizes = {
    "butane": 14,
    "alcohol-a": 15,
    "alcohol-b": 15,
    "E-pentene": 15,
    "Z-pentene": 15,
    "ethyl-acetate": 14,
    "phenetole": 19,
    "methylcyclohexane": 21,
    "cyclododecane": 36,
    "acetanilide": 19,
    "branched-ether": 21,
}


def seed_ok(seed):
    return type(seed) is int and seed != 0 and -(2**63) <= seed < 2**63


def xyz(coords, atoms):
    require(
        len(coords) == 3 * atoms
        and all(type(x) in (int, float) and isfinite(x) for x in coords),
        "incomplete or nonfinite coordinates",
    )


def inspect(rows, mode):
    if mode == "population":
        frames, draws, histogram = rows[:-1025], rows[-1025:-1], rows[-1]
        expected = [(name, seed) for name in sizes for seed in (7, 53, 212)]
        require(len({row[0] for row in draws}) == 1024, "repeated seed")
        counts = [0, 0, 0]
        for seed, basin, coords in draws:
            require(seed_ok(seed) and type(basin) is int and basin in (0, 1, 2), "draw")
            xyz(coords, sizes["butane"])
            counts[basin] += 1
        require(histogram == counts, "histogram does not match returned frames")
    else:
        require(mode in ("stress", "holdout"), "unknown protocol")
        frames, histogram = rows, None
        ids = ["alcohol-a", "alcohol-b", "E-pentene", "Z-pentene", "cyclododecane"]
        if mode == "holdout":
            ids = ids[:2]
        seeds = dict.fromkeys(r["seed"] for r in frames)
        require(len(seeds) == 64, "stress seed count")
        expected = [(name, seed) for seed in seeds for name in ids]
    streams = []
    for key, group in groupby(frames, key=lambda f: (f["id"], f["seed"])):
        name, seed = key
        require(name in sizes and seed_ok(seed), "unexpected stream")
        streams.append(key)
        group = list(group)
        require(2 <= len(group) <= 6, "stream length")
        for n, row in enumerate(group):
            require(type(row["ordinal"]) is int and row["ordinal"] == n, "stream order")
            for key in ("raw", "relaxed"):
                xyz(row[key], sizes[name])
            before, after = row["initialEnergy"], row["finalEnergy"]
            require(
                isfinite(before) and isfinite(after) and after <= before + 1e-8,
                "invalid descent",
            )
    require(streams == expected, "missing or reordered streams")
    return dict(
        streams=len(streams),
        frames=len(frames),
        byStructure=Counter(f["id"] for f in frames),
        firstReturnBins=histogram,
    )


def challenge(rows, mode):
    altered = [
        [dict(rows[0], ordinal=1), *rows[1:]],
        [dict(rows[0], raw=rows[0]["raw"][3:]), *rows[1:]],
        [dict(rows[0], finalEnergy=rows[0]["initialEnergy"] + 1), *rows[1:]],
        [
            row
            for row in rows
            if not isinstance(row, dict) or row["seed"] != rows[0]["seed"]
        ],
    ]
    if mode == "population":
        altered.append([*rows[:-1], [1024, 0, 0]])
    for candidate in altered:
        try:
            inspect(candidate, mode)
        except ValueError:
            continue
        raise ValueError("accepted damaged " + mode + " stream")
    return len(altered)


def capture():
    cp = os.pathsep.join(
        [str(pilot / "target/test-classes"), (pilot / "target/cp").read_text().strip()]
    )
    report = dict(pin=lock["sha"], jar=sha(jar), suite=sha(suite), probe=sha(probe))
    previous = set()
    for mode in ("population", "stress", "holdout"):
        results = []
        for i in (1, 2):
            path = local / f"{mode}-{i}.jsonl"
            with path.open("wb") as out:
                run(
                    "java",
                    "-ea",
                    "-Xmx512m",
                    "-cp",
                    cp,
                    probe,
                    mode,
                    stdout=out,
                    timeout=300,
                )
            results.append(path)
        require(results[0].read_bytes() == results[1].read_bytes(), mode + " replay")
        rows = [loads(line) for line in results[0].read_text().splitlines()]
        report[mode] = dict(sha256=sha(results[0]), **inspect(rows, mode))
        seeds = {r["seed"] for r in rows if isinstance(r, dict)}
        if mode == "population":
            seeds.update(r[0] for r in rows[-1025:-1])
        require(not seeds.intersection(previous), "seed reused across protocols")
        previous.update(seeds)
        report[mode]["rejected"] = challenge(rows, mode)
        print(mode, report[mode], flush=True)
    write(local / "populations.json", report)
