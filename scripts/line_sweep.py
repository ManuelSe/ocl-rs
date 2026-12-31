"""Recount reversal and non-reversal trials without using the optimizer."""

from collections import Counter
from hashlib import sha256
from itertools import product, zip_longest
import json
from math import isfinite
from pathlib import Path
import sys

CURVATURE = (
    0.125,
    0.5,
    1,
    1.5,
    1.875,
    1.9,
    1.92,
    1.9375,
    1.96875,
    1.99,
    2,
    2.25,
    3,
    5,
    8,
    16,
    64,
    256,
)
BUILDS = (
    "pin",
    "current26",
    "master",
    "point",
    "slope",
    "both",
    "force-021",
    "pool",
    "union93",
    "union94",
)


def cases():
    return product(CURVATURE, (0, 1, -2), (-1, 1), range(1, 257))


def read_row(line, case):
    k, start, sign, i = case
    fields = line.split()
    if (
        len(fields) != 12
        or tuple(map(float, fields[:4])) != case
        or fields[7] not in ("true", "false")
    ):
        raise ValueError("case order or outcome")
    first, second, steps, end, best, final, calls = (
        float(fields[j]) for j in (4, 5, 6, 8, 9, 10, 11)
    )
    if not all(map(isfinite, (first, second, steps, end, best, final, calls))):
        raise ValueError("non-finite")
    if not (steps.is_integer() and 1 <= steps <= 41 and calls.is_integer() and 1 <= calls <= 820):
        raise ValueError("trial count")
    d = i / 2048
    if first != start + sign * min(0.1, k * d):
        raise ValueError("initial trial")
    # Project onto the initial direction. A reversal is needed if a lower
    # point is beyond the minimum and retains more than 90% of the slope.
    y = sign * (first - start) - d
    reversal = y < d and (k * y) / (k * d) > 0.9

    def distance(x):
        return abs((x - start) - sign * d)

    def energy(x):
        r = distance(x)
        return 0.5 * k * r * r

    if not 0 <= best <= min(energy(start), energy(first), energy(end)):
        raise ValueError("best recorded energy")
    if steps >= 2 and best > energy(second):
        raise ValueError("second energy")
    return (
        reversal,
        energy(end) > best,
        k * distance(final) < 1e-8,
        distance(final),
        fields[7] == "true",
    )


def count(before, after, plan=None):
    stats = Counter()
    for case, left, right in zip_longest(cases() if plan is None else plan, before, after):
        if case is None or not left or not right:
            raise ValueError("incomplete panel")
        a = read_row(left, case)
        b = read_row(right, case)
        stats["rows"] += 1
        stats["reversals"] += a[0]
        stats["changed"] += left != right
        stats["changedElsewhere"] += left != right and not a[0]
        stats["lostBest"] += b[1]
        stats["converged"] += b[2]
        stats["improved"] += b[3] < a[3]
        stats["worse"] += b[3] > a[3]
        stats["firstSearchAccepted"] += b[4]
    return dict(stats)


def audit(root):
    results = {}
    for tag in BUILDS:
        a, b = (root / f"{tag}-{flag}.txt" for flag in ("ea", "da"))
        if a.read_bytes() != b.read_bytes():
            raise ValueError("assertion drift")
        with (root / "pin-ea.txt").open() as base, a.open() as candidate:
            results[tag] = dict(sha256=sha256(a.read_bytes()).hexdigest(), **count(base, candidate))
    return results


if __name__ == "__main__":
    results = audit(Path(sys.argv[1]))
    print(json.dumps(results, indent=2, sort_keys=True))
    raise SystemExit(
        2
        if any(d["lostBest"] or d["worse"] or d["converged"] != d["rows"] for d in results.values())
        else 0
    )
