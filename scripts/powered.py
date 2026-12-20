"""Paired traversal and first-return conformer equivalence, development protocol v1."""

from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import math
from itertools import combinations
from common import Path, jar, local, lock, output, read, require, run, sha, write

probe = Path("validation/ensembles/PoweredProbe.java")
cases = {
    "CCCC": (0, 1, 2, 3),
    "C(C)CC": (1, 0, 2, 3),
    "CCCCl": (0, 1, 2, 3),
    "ClCCC": (3, 2, 1, 0),
}
N = 8192
seeds = [
    int.from_bytes(hashlib.sha256(f"ocl-powered-v1/{i}".encode()).digest()[:6], "big")
    for i in range(N)
]
require(0 not in seeds and len(set(seeds)) == N, "invalid seed schedule")


def radius(width):
    return width * math.sqrt(math.log(24 / 0.01) / (2 * N))


def power():
    risk = 0
    for width, margin in [(1, 0.05), (2, 0.09)]:
        slack = (margin - radius(width)) / width
        require(slack > 0, "insufficient precision")
        risk += 12 * math.exp(-2 * N * slack**2)
    require(risk < 0.01, "insufficient power")
    return 1 - risk


def replay():
    power()

    def shard(task):
        i, start = task
        path = local / f"powered-{i}-{start}.part"
        with path.open("wb") as stream:
            run(
                "java",
                "-Xmx256m",
                "-cp",
                jar,
                probe,
                *cases,
                input="".join(f"{s}\n" for s in seeds[start : start + 512]).encode(),
                stdout=stream,
                timeout=600,
            )
        return path

    with ThreadPoolExecutor(max_workers=4) as pool:
        for i in (1, 2):
            with (local / f"powered-{i}.txt").open("wb") as stream:
                for path in pool.map(shard, [(i, s) for s in range(0, N, 512)]):
                    stream.write(path.read_bytes())
                    path.unlink()


def sub(x, y):
    return tuple(i - j for i, j in zip(x, y, strict=True))


def dot(x, y):
    return sum(i * j for i, j in zip(x, y, strict=True))


def basin(a, b, c, d):
    axis = sub(c, b)
    length = math.hypot(*axis)
    require(1.1 < length < 1.8, "central length")
    unit = [x / length for x in axis]

    def orthogonal(v):
        along = dot(v, unit)
        return sub(v, [along * x for x in unit])

    x, y = orthogonal(sub(a, b)), orthogonal(sub(d, c))
    scale = math.hypot(*x) * math.hypot(*y)
    require(scale > 0.25, "collinear")
    cosine = dot(x, y) / scale
    require(4 * cosine**3 - 3 * cosine < 0, "eclipsed")
    if cosine < 0:
        return 0
    signed = sum(
        unit[i] * (x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2]) for i in range(3)
    )
    return 1 if signed > 0 else 2


def classify(line, seed, name):
    fields = line.split()
    require(len(fields) == 24 and fields[:2] == [str(seed), name], "record key")
    index = cases[name]
    elements = [int(fields[2 + 4 * i]) for i in index]
    require(elements == [6, 6, 6, 17 if "Cl" in name else 6], "atomic numbers")
    xyz = [tuple(map(float, fields[3 + 4 * i : 6 + 4 * i])) for i in index]
    require(all(math.isfinite(x) for p in xyz for x in p), "nonfinite position")
    for (i, j), bond in zip(combinations(range(4), 2), fields[18:], strict=True):
        u, v = index.index(i), index.index(j)
        adjacent = abs(u - v) == 1
        require(int(bond) == int(adjacent), "wrong connectivity")
        length = math.dist(xyz[u], xyz[v])
        require(
            1.1 < length < 2.05 if adjacent else length > 1.9, "heavy atom distance"
        )
    return basin(*xyz)


def read_frames(lines):
    for seed in seeds:
        yield tuple(classify(next(lines, ""), seed, name) for name in cases)
    require(next(lines, None) is None, "extra record")


def compare(rows):
    require(len(rows) == N, "missing block")
    results = []
    for k in range(3):
        for i in range(2):
            probability = sum(r[i] == k for r in rows) / N
            results.append((probability - 1 / 3, 1, 0.05))
        for i in [0, 2]:
            diff = sum((r[i] == k) - (r[i + 1] == k) for r in rows) / N
            results.append((diff, 2, 0.09))
    require(len(results) == 12, "comparison count")
    for i, (effect, width, margin) in enumerate(results):
        require(
            abs(effect) + radius(width) < margin,
            f"failed equivalence {i} effect {effect}",
        )
    return results


def controls(lines):
    failures = 0

    def reject(fn, *args):
        nonlocal failures
        try:
            fn(*args)
        except ValueError:
            failures += 1
            return
        raise ValueError("negative control accepted")

    for i, value in [(0, "0"), (1, "ClCCC"), (2, "7"), (3, "nan"), (18, "0")]:
        fields = lines[0].split()
        fields[i] = value
        reject(classify, " ".join(fields), seeds[0], "CCCC")
    reject(list, read_frames(iter(lines[:1])))
    reject(list, read_frames(iter([*lines, lines[0]])))
    for state, (y, z) in enumerate(
        [(-1, 0), (0.5, math.sqrt(0.75)), (0.5, -math.sqrt(0.75))]
    ):
        p = [(0, 1, 0), (0, 0, 0), (1.5, 0, 0), (1.5, y, z)]
        require(basin(*p) == basin(*reversed(p)) == state, "ideal state")
    reject(basin, *p[:3], (1.5, 1, 0))
    reject(basin, *p[:3], (1.5, 0, 0))
    balanced = [(k % 3,) * 4 for k in range(N)]
    compare(balanced)
    reject(compare, balanced[:-1])
    # A point estimate inside a margin is insufficient when the interval crosses it.
    reject(compare, [(0, 0, 1, 1) if i < 500 else r for i, r in enumerate(balanced)])
    reject(
        compare, [(r[0], r[1], 0, 1) if i < 500 else r for i, r in enumerate(balanced)]
    )
    reject(compare, [(a, b, c, 0) for a, b, c, _ in balanced])
    return failures


def binding():
    build = read(local / "build.json")
    require(
        build["inputs"]["pin"] == lock and build["jar"] == sha(jar), "run build-java"
    )
    return dict(
        pin=lock["sha"],
        jar=sha(jar),
        probe=sha(probe),
        common=sha("scripts/common.py"),
        comparator=sha(__file__),
        build=sha(local / "build.json"),
        runtime=output("java", "--version"),
    )


def inspect():
    first = local / "powered-1.txt"
    require(sha(first) == sha(local / "powered-2.txt"), "first-return replay drift")
    lines = first.read_text().splitlines()
    rows = list(read_frames(iter(lines)))
    results = compare(rows)
    rejected = controls(lines)
    names = list(cases)
    reports = []
    for i, (effect, width, margin) in enumerate(results):
        j = i % 4
        label = (
            names[j]
            if j < 2
            else names[2 * (j - 2)] + " minus " + names[2 * (j - 2) + 1]
        )
        reports.append(
            dict(
                case=label,
                basin=["anti", "positive", "negative"][i // 4],
                margin=margin,
                effect=effect,
                interval=[effect - radius(width), effect + radius(width)],
            )
        )
    return dict(
        blocks=N,
        frames=len(lines),
        capture=sha(first),
        rejected=rejected,
        bins={
            name: [sum(row[i] == b for row in rows) for b in range(3)]
            for i, name in enumerate(names)
        },
        discordant={names[i]: sum(r[i] != r[i + 1] for r in rows) for i in [0, 2]},
        powerLowerBound=power(),
        familyError=0.01,
        comparisons=reports,
    )


def main():
    path = local / "powered.json"
    path.unlink(missing_ok=True)
    source = binding()
    replay()
    report = inspect()
    require(source == binding(), "changed inputs")
    write(path, dict(**source, **report))
    print(report["frames"], "first returns, both passes identical")
    print(report["bins"], report["discordant"], report["rejected"], "controls rejected")


if __name__ == "__main__":
    with (local / "powered.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
