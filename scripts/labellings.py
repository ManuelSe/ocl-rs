"""Count labelled trees independently by degree via Prüfer words and automorphisms."""

from collections import Counter
from math import factorial
from common import Path, local, read, require, sha, lock, write
from functools import cache
import argparse


@cache
def branch(children):
    a = 1
    size = 1
    for child, count in Counter(children).items():
        size += sizes[child] * count
        a *= orders[child] ** count * factorial(count)
    sizes.append(size)
    orders.append(a)
    return len(sizes) - 1


sizes, orders = [], []


def contribution(parents):
    n = len(parents)
    children = [[] for _ in parents]
    require(parents[0] == -1, "missing root")
    for i in range(n - 1, 0, -1):
        require(0 <= parents[i] < i, "parent order")
        children[parents[i]].append(branch(tuple(sorted(children[i]))))
    parts = children[0]
    require(2 * max(sizes[x] for x in parts) <= n, "centroid")
    degree = [0] * 5
    degree[len(parts)] += 1
    for c in children[1:]:
        degree[len(c) + 1] += 1
    i = branch(tuple(sorted(parts)))
    order = orders[i]
    # Swapping equal halves is an extra symmetry across a central edge.
    for j, x in enumerate(parts):
        if 2 * sizes[x] == n:
            if branch(tuple(sorted(parts[:j] + parts[j + 1 :]))) == x:
                order *= 2
    numerator = factorial(n)
    require(sizes[i] == n and numerator % order == 0, "automorphism order")
    return tuple(degree[1:]), numerator // order


def expected(n):
    for d4 in range(n):
        for d3 in range(n):
            d1 = 2 + d3 + 2 * d4
            d2 = n - d1 - d3 - d4
            if d2 < 0:
                continue
            vector = (d1, d2, d3, d4)
            denom = 1
            for i, count in enumerate(vector):
                denom *= factorial(count) * factorial(i) ** count
            yield vector, factorial(n) * factorial(n - 2) // denom


def audit(folder):
    raw = folder / "parents.csv"
    report = read(folder / "report.json")
    require(
        report["pin"] == lock["sha"] and report["inputs"] == sha(raw), "input digest"
    )
    counts = Counter()
    results = []

    def check(n, seen):
        require(counts == dict(expected(n)), f"C{n} degree profile")
        require(seen == report["counts"][n - 1], f"C{n} size")
        results.append(
            dict(
                carbons=n,
                skeletons=seen,
                profiles=len(counts),
                labelled=sum(counts.values()),
            )
        )

    with raw.open() as f:
        require(f.readline() == "-1\n", "methane")
        results.append(dict(carbons=1, skeletons=1, profiles=1, labelled=1))
        current = 2
        seen = 0
        for row in f:
            parents = list(map(int, row.split(",")))
            if len(parents) != current:
                check(current, seen)
                current += 1
                require(current == len(parents), "size sequence")
                counts.clear()
                seen = 0
            key, value = contribution(parents)
            counts[key] += value
            seen += 1
        if seen:
            check(current, seen)
    require(
        [r["skeletons"] for r in results] == report["counts"]
        and sum(report["counts"]) == report["structures"],
        "incomplete enumeration",
    )
    write(
        folder / "labellings.json",
        dict(pin=lock["sha"], inputs=sha(raw), source=sha(__file__), sizes=results),
    )
    print(
        report["structures"],
        "skeletons",
        sum(r["profiles"] for r in results),
        "profiles",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?", default=local / "alkanes-21-3")
    audit(parser.parse_args().folder)
