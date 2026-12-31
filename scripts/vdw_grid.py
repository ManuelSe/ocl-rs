"""Decimal pair parameters and radial finite differences against isolated Java terms."""

import csv
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

TABLE = Path("upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/vanderwaals.csv")
HASH = "c027ba61c858bbc2fc8f1e2a511f878d0b768b91b4826c67daa822e9c2928292"
TYPES = [*range(1, 83), *range(87, 100)]
STEPS = (1, 2, 3, 4, 6, 8, 16)
INITIAL = (1, -2, 3, -4, 5, -6)
DIRECTION = (-2, 3, -6, 2, -3, 6)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parameters():
    raw = TABLE.read_bytes()
    require(sha256(raw).hexdigest() == HASH, "parameter digest")
    rows = csv.reader(raw.decode("ascii").splitlines(), quotechar="'")
    require(next(rows) == ["95"] and next(rows) == ["int"] + ["float"] * 4 + ["char"], "table")
    params = {}
    for t, row in zip(TYPES, rows, strict=True):
        number, a, n, c, g, mark = row
        require(int(number) == t and mark in ("D", "A", "-"), "type")
        params[t] = D(c) * D(a).sqrt().sqrt(), D(g) * D(a), (D(a) / D(n)).sqrt(), mark
    return params


def pair(a, b):
    x, u, p, i = a
    y, v, q, j = b
    r = (x + y) / 2
    if "D" not in (i, j):
        r *= 1 + (1 - (-12 * ((x - y) / (x + y)) ** 2).exp()) / 5
    depth = D("181.16") * u * v / (p + q) / r**6
    if {i, j} == {"A", "D"}:
        return 4 * r / 5, depth / 2
    return r, depth


def scalar(r, minimum, depth):
    x = r / minimum
    return depth * (107 / (100 * x + 7)) ** 7 * (112 / (100 * x**7 + 12) - 2)


def relative(a, b):
    return abs(a - b) / max(1, abs(b))


def values(k, minimum, depth):
    r = D(7 * k) / 8

    def diff(h):
        return (scalar(r + h, minimum, depth) - scalar(r - h, minimum, depth)) / (2 * h)

    d = diff(D("1e-16"))
    half = diff(D("5e-17"))
    error = relative(d, half)
    require(error < D("1e-24"), "derivative convergence")
    return (
        scalar(r, minimum, depth),
        [s + half * i / 7 for s, i in zip(INITIAL, DIRECTION, strict=True)],
        error,
    )


def compare(lines, params):
    stats = {}

    def record(field, error, limit, key):
        require(error.is_finite() and error < limit, f"{key} {field} {error}")
        if field not in stats or error > stats[field][0]:
            stats[field] = (error, key)

    count = 0
    for i, j in product(params, repeat=2):
        a, b = params[i], params[j]
        label = next(lines, "").split()
        require(len(label) == 6 and label[:4] == [str(i), str(j), a[3], b[3]], "identity")
        minimum, depth = pair(a, b)
        for field, s, want in zip(("radius", "depth"), label[4:], (minimum, depth), strict=True):
            record(field, abs(D(s) - want), D("2e-14"), [i, j])
        for k in STEPS:
            obs = next(lines, "").split()
            require(len(obs) == 8 and obs[0] == str(k), "scale")
            want, gradient, convergence = values(k, minimum, depth)
            record("convergence", convergence, D("1e-24"), [i, j, k])
            record("energy", relative(D(obs[1]), want), D("5e-13"), [i, j, k])
            for axis, (given, expected) in enumerate(zip(obs[2:], gradient, strict=True)):
                record("gradient", relative(D(given), expected), D("5e-13"), [i, j, k, axis])
            count += 1
    require(next(lines, None) is None, "trailing rows")
    return dict(
        pairs=len(params) ** 2,
        energies=count,
        components=count * 6,
        maxima={k: [str(x), case] for k, (x, case) in stats.items()},
    )


def inspect(path):
    raw = path.read_bytes()
    with localcontext() as ctx:
        ctx.prec = 64
        result = compare(iter(raw.decode("ascii").splitlines()), parameters())
    return dict(
        **result,
        table=HASH,
        raw=sha256(raw).hexdigest(),
        checker=sha256(Path(__file__).read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(inspect(Path(sys.argv[1])), indent=2, sort_keys=True))
