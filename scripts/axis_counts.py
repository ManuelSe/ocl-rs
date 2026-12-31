"""Compare group membership and geometry under permutations of repeated axes."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json, sys
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def designs():
    for n in range(2, 6):
        settings = [(0, 0, 0), (2, 0, 0), (2, 0, 256), (1, -1, 0), (1, 0, 0)]
        if n > 2:
            settings.extend((1, k, 0) for k in range(1, n))
        for d, (t, split, mode), seed, mask in product(
            (0, 1), settings, (0, 11, 32), range(1 << n)
        ):
            yield n, d, t, split, mode, seed, mask


def source(n, d, t, split, mode, seed, mask):
    axes = []
    for j in range(n):
        group = j if split == -1 else int(split > 0 and j >= split)
        if seed:
            group = 7 - group
        axes.append((t, group if t else -1, int(j == 0 and d), (mask >> j) & 1))
    return sorted(axes)


def parse(text, n):
    rows = [tuple(map(int, entry.split(":"))) for entry in text.split(";")]
    require(len(rows) == n, "axis count")
    for t, g, d, p in rows:
        require(
            t in (0, 1, 2) and (0 <= g < 32 if t else g == -1) and d in (0, 1) and p in (-1, 0, 1),
            "annotation",
        )
    return sorted(rows)


def identity(axes, mode):
    # Copies can exchange positions within a group. Numeric group labels are arbitrary.
    groups = defaultdict(list)
    for t, g, d, p in axes:
        if p == -1:
            return None
        groups[t, g].append((d, p))
    keys = []
    for (t, g), members in groups.items():
        direct = tuple(sorted(members))
        if t == 1 or (t == 2 and not mode):
            direct = min(direct, tuple(sorted((d, 1 - p) for d, p in members)))
        keys.append((t, direct))
    return tuple(sorted(keys))


def check(lines):
    wanted = set(designs())
    observed = defaultdict(set)
    reverse = defaultdict(set)
    perm = defaultdict(set)
    counts = Counter()
    issues = defaultdict(Counter)
    for line in lines:
        fields = line.split("\t")
        require(len(fields) == 13 and all(fields), "columns")
        case = tuple(map(int, fields[:7]))
        require(case in wanted, "duplicate or unexpected")
        wanted.remove(case)
        n, d, t, split, mode, seed, mask = case
        drawn = source(*case)
        require(parse(fields[7], n) == drawn, "drawing")
        expected = identity(drawn, mode)
        key = (
            "two"
            if split > 0
            else (
                "independent"
                if split < 0
                else "absolute" if not t else "and" if t == 1 else "directed" if mode else "or"
            )
        )
        name = ("oneDifferent-" if d else "identical-") + key
        counts[name] += 1
        code = fields[8]
        observed[name, expected].add(code)
        reverse[name, code].add(expected)
        perm[name, case[:5], mask].add(code)
        for j, label in ((9, "copy"), (11, "decode")):
            if identity(parse(fields[j], n), mode) != expected:
                issues[name][label + "Class"] += 1
            if fields[j + 1] != code:
                issues[name][label + "Id"] += 1
    require(not wanted, "missing")
    totals = Counter()
    for name, k in observed:
        totals[name] += 1
    for label, sets in (("split", observed), ("collision", reverse), ("permutation", perm)):
        for k, values in sets.items():
            if len(values) > 1:
                issues[k[0]][label] += 1
    return dict(counts=counts, classes=totals, issues=issues)


def report(folder, probe, builds):
    results = {}
    for name in builds:
        a, b = [(folder / f"{name}-{flag}.tsv").read_bytes() for flag in ("ea", "da")]
        require(a == b, "assertion modes")
        results[name] = dict(digest=sha256(a).hexdigest(), **check(a.decode().splitlines()))
    return dict(
        reader=sha256(Path(__file__).read_bytes()).hexdigest(),
        probe=sha256(probe.read_bytes()).hexdigest(),
        results=results,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]), indent=2, sort_keys=True
        )
    )
