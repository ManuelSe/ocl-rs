"""Compare the fitting panel to rational normal equations with cofactor inverses."""

import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path


def minor(a, i, j):
    return [r[:j] + r[j + 1 :] for k, r in enumerate(a) if k != i]


def det(a):
    if not a:
        return 1
    return sum((-1) ** i * v * det(minor(a, 0, i)) for i, v in enumerate(a[0]))


def inverse(xs, sigma, powers):
    a = [
        [sum(Q(x ** (i + j), s * s) for x, s in zip(xs, sigma, strict=True)) for j in powers]
        for i in powers
    ]
    d = det(a)
    return [
        [(-1) ** (i + j) * det(minor(a, j, i)) / d for j in range(len(a))] for i in range(len(a))
    ]


def lines():
    for h, errors in enumerate(itertools.product(range(1, 4), repeat=4)):
        for mode in [0, 1, -1]:
            sigma = errors if mode else (1,) * 4
            c = inverse(range(4), sigma, [0, 1])
            y = [1, 3, 5, 8]
            v = [
                sum(Q(t * i**k, s * s) for i, (t, s) in enumerate(zip(y, sigma, strict=True)))
                for k in range(2)
            ]
            a, b = (r[0] * v[0] + r[1] * v[1] for r in c)
            chi = sum(
                ((t - a - b * i) / s) ** 2 for i, (t, s) in enumerate(zip(y, sigma, strict=True))
            )
            scale = 1 if mode else chi / 2
            yield f"line {h} {mode}", [
                a,
                b,
                chi,
                math.sqrt(scale * c[0][0]),
                math.sqrt(scale * c[1][1]),
                math.exp(-chi / 2) if mode else 1,
            ]


def masks():
    for p in itertools.permutations(range(4)):
        code = sum(x * 4 ** (3 - i) for i, x in enumerate(p))
        for bits in range(1, 16):
            active = [i for i in range(4) if bits >> i & 1]
            for mode, sigma in enumerate([[1] * 5, [1, 2, 1, 2, 3]]):
                sub = inverse(range(-2, 3), sigma, [p[i] for i in active])
                full = [0] * 16
                for i, r in enumerate(active):
                    for j, c in enumerate(active):
                        full[4 * r + c] = sub[i][j]
                yield f"mask {code} {bits} {mode}", [0, *[x + 1 for x in p], *full]


def compare(path, refs):
    raw = path.read_bytes()
    failures = dict(line=0, mask=0)
    maxima = dict(line=0.0, q=0.0, coefficients=0.0, chi=0.0, covariance=0.0)
    for line, (key, expected) in zip(raw.decode().splitlines(), refs, strict=True):
        kind = key.split()[0]
        if not line.startswith(key + " "):
            raise ValueError(key)
        vals = list(map(float, line[len(key) :].split()))
        failed = False
        for i, (v, t) in enumerate(zip(vals, expected, strict=True)):
            if not math.isfinite(v):
                raise ValueError(key)
            name = (
                ("q" if i == 5 else "line")
                if kind == "line"
                else ("chi" if i == 0 else "coefficients" if i <= 4 else "covariance")
            )
            error = abs(v - float(t))
            maxima[name] = max(maxima[name], error)
            if (
                error
                > dict(q=3e-7, chi=1e-23, line=1e-12, coefficients=1e-12, covariance=1e-12)[name]
            ):
                if name in ("chi", "coefficients"):
                    raise ValueError(key)
                failed = True
        failures[kind] += failed
    return dict(sha256=hashlib.sha256(raw).hexdigest(), failures=failures, maxima=maxima)


if __name__ == "__main__":
    refs = [*lines(), *masks()]
    report = {}
    for name in (
        "pin",
        "current26",
        "master",
        "numerical-002",
        "numerical-003",
        "group",
        "union77",
        "union78",
    ):
        ea, da = [
            compare(Path(sys.argv[1]) / f"{name}-{flag}.panel", refs) for flag in ("ea", "da")
        ]
        if ea != da:
            raise ValueError(name)
        report[name] = ea
    print(json.dumps(report, indent=2, sort_keys=True))
