"""Check returned cycle identities against an independent graph enumeration."""

import argparse
import opposite_paths
from collections import Counter
from pathlib import Path

from ccd_shortcuts import inputs
from common import loads, require, sha, write
from ring_walk import cycles, distances, controls


def normalize(atoms):
    first = atoms.index(min(atoms))
    ring = tuple(atoms[first:] + atoms[:first])
    return ring if ring[1] < ring[-1] else ring[:1] + ring[:0:-1]


def graph(row):
    g = {i: set() for i, a in enumerate(row["atoms"]) if a[0] != 1}
    for u, v, _ in row["bonds"]:
        if u in g and v in g:
            require(v != u and u not in g[v], "non-simple input")
            g[u].add(v)
            g[v].add(u)
    return g


def check(entries, bonds, dist, expected):
    seen = set()
    retained = set()
    for entry in entries:
        a, b = entry["atoms"], entry["bonds"]
        n = len(a)
        require(3 <= n <= 100 and n == len(set(a)) and len(b) == n, "cycle length")
        for i, k in enumerate(b):
            require(
                0 <= k < len(bonds) and set(bonds[k][:2]) == {a[i], a[(i + 1) % n]},
                "bond mapping",
            )
        key = normalize(a)
        require(key not in seen, "repeated ring")
        seen.add(key)
        # A shortcut is a vertex pair whose graph distance beats both arcs.
        good = all(
            dist[u][a[j]] == min(j - i, n - j + i)
            for i, u in enumerate(a)
            for j in range(i + 1, n)
        )
        require(good == (key in expected), "independent membership")
        if good:
            retained.add(key)
    require(retained <= expected, "incorrect retained set")
    if len(entries) < 1024:
        require(retained == expected, "missing below threshold")
    return retained


def analyze(source, capture):
    ids = inputs(source)
    totals = Counter()
    at_limit = {}
    maximum = 0
    with source.open() as rows, capture.open() as results:
        for key, raw, line in zip(ids, rows, results, strict=True):
            row = loads(raw)
            name, a, b = loads(line)
            require(key == name == row["id"], "order")
            g = graph(row)
            expected = set(cycles(g))
            maximum = max(maximum, opposite_paths.audit(row, expected))
            dist = distances(g)
            x, y = (check(data, row["bonds"], dist, expected) for data in (a, b))
            totals.update(
                records=1,
                distinct=len(expected),
                original=len(x),
                reverse=len(y),
                either=len(x | y),
                both=len(x & y),
                changed=int(x != y),
                incomplete=int(expected != x or expected != y),
                incompleteUnion=int(x | y != expected),
                missedBoth=len(expected - (x | y)),
            )
            if max(len(a), len(b)) >= 1024:
                at_limit[key] = {
                    label: dict(Counter(map(len, entries)))
                    for label, entries in (
                        ("expected", expected),
                        ("original", x),
                        ("reverse", y),
                        ("missedBoth", expected - (x | y)),
                    )
                }
    return dict(
        source=sha(source),
        capture=sha(capture),
        totals=totals,
        longest=maximum,
        threshold=at_limit,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("source", "capture", "report"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    controls()
    result = analyze(args.source, args.capture)
    write(args.report, result)
    print(result["totals"], len(result["threshold"]))
