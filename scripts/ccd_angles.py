"""Enumerate angle terms on CCD trees and differentiate by rotating both arms."""

from collections import Counter, defaultdict
from itertools import combinations
import math
import json
from pathlib import Path
import struct
import sys

from rdkit import rdBase
from ccd_vdw import topology
from ccd_bond_charge import distance
from ccd_vdw_input import rows, require, digest

CONV = 143.9325


def parameters(row):
    m, p, adj = topology(row)
    types = tuple(p.GetMMFFAtomType(i) for i in range(len(adj)))
    orientation = []
    angles = {}
    couplings = {}
    for j, near in enumerate(adj):
        for i, k in combinations(sorted(near), 2):
            a = p.GetMMFFAngleBendParams(m, i, j, k)
            reverse = p.GetMMFFAngleBendParams(m, k, j, i)
            require(a is not None and reverse is not None and a[0] == reverse[0], "angle class")
            for left, right in zip(a[1:], reverse[1:], strict=True):
                delta = abs(left - right)
                require(delta < 2e-11, "angle orientation")
                if delta:
                    orientation.append(delta)
            _, ka, theta = a
            linear = types[j] == 4
            require(linear == (theta == 180), f"linear {row['id']} {types[j]} {theta}")
            angles[i, j, k] = linear, ka, theta
            b = p.GetMMFFStretchBendParams(m, i, j, k)
            c = p.GetMMFFStretchBendParams(m, k, j, i)
            if b is None:
                require(c is None, "coupling missing")
                continue
            _, ki, kk = b
            require(not linear and c is not None and c[1:] == (kk, ki), "coupling orientation")
            if max(abs(ki), abs(kk)) > 1e-4:
                ri = p.GetMMFFBondStretchParams(m, i, j)[2]
                rk = p.GetMMFFBondStretchParams(m, k, j)[2]
                couplings[i, j, k] = theta, ri, rk, ki, kk
    return types, (angles, couplings), orientation


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b * z - c * y, c * x - a * z, a * y - b * x


def contribution(xyz, ijk, params):
    i, j, k = ijk
    r, u = distance(xyz, i, j)
    s, v = distance(xyz, k, j)
    w = cross(u, v)
    sn = math.hypot(*w)
    cs = math.fsum(x * y for x, y in zip(u, v, strict=True))
    theta = math.atan2(sn, cs)
    di = dk = 0
    if len(params) == 3 and params[0]:
        force = CONV * params[1]
        e = force * (1 + cs)
        ratio = -force
    else:
        require(sn > 0, "singular nonlinear angle")
        if len(params) == 3:
            _, ka, ref = params
            x = theta - math.radians(ref)
            b = -0.006981317 * math.degrees(x)
            e = 0.5 * CONV * ka * x * x * (1 + b)
            slope = CONV * ka * x * (1 + 1.5 * b)
        else:
            ref, ri, rk, ki, kk = params
            x = theta - math.radians(ref)
            slope = CONV * ((r - ri) * ki + (s - rk) * kk)
            e = x * slope
            di, dk = CONV * x * ki, CONV * x * kk
        ratio = slope / sn
    gi = [di * x + ratio * y / r for x, y in zip(u, cross(u, w), strict=True)]
    gk = [dk * x + ratio * y / s for x, y in zip(v, cross(w, v), strict=True)]
    return e, (gi, [-a - b for a, b in zip(gi, gk, strict=True)], gk)


def totals(atoms, pairs):
    xyz = [a[3:] for a in atoms]
    acc = [[] for _ in range(2 + 3 * len(atoms))]
    for key, params in pairs.items():
        e, grads = contribution(xyz, key, params)
        acc[0].append(e)
        if all(atoms[t][0] != 1 for t in key):
            acc[1].append(e)
        for idx, g in zip(key, grads, strict=True):
            for i, v in enumerate(g):
                acc[2 + 3 * idx + i].append(v)
    return [(math.fsum(t), max(1, math.fsum(map(abs, t)))) for t in acc]


def analyze(path, raw):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    counts = Counter()
    maxima = defaultdict(float)
    capture = digest(raw)
    missing = {}
    with raw.open("rb") as stream:

        def read(fmt):
            spec = ">" + fmt
            return struct.unpack(spec, stream.read(struct.calcsize(spec)))

        def check(field, a, b, tol=2e-11, scale=1):
            err = abs(a - b) / scale
            require(err < tol, f"{key} {ijk} {field} {a} != {b}")
            maxima[field] = max(maxima[field], err)

        names = ("angle", "coupling")
        for row in rows(path):
            key = row["id"]
            types, groups, orientation = parameters(row)
            counts["orientationDeltas"] += len(orientation)
            maxima["orientation"] = max([maxima["orientation"], *orientation])
            n = len(types)
            counts["records"] += 1
            counts["atoms"] += n
            counts["linear"] += sum(x[0] for x in groups[0].values())
            counts["asymmetric"] += sum(x[-1] != x[-2] for x in groups[1].values())
            absent = sum(None in a[3:] for a in row["atoms"])
            if absent:
                missing[key] = absent
            for name, group in zip(names, groups, strict=True):
                counts[name] += len(group)
            expected = [] if absent else [totals(row["atoms"], g) for g in groups]
            for rev in range(2):
                require(
                    stream.read(read("H")[0]) == key.encode("ascii") and read("Bi") == (rev, n),
                    "header",
                )
                require(read(f"{n}i") == types, "types")
                for name, group in zip(names, groups, strict=True):
                    require(read("i") == (len(group),), f"{key} {name} count")
                    seen = set()
                    for _ in group:
                        i, j, k = read("iii")
                        ijk = min(i, k), j, max(i, k)
                        require(ijk in group and ijk not in seen, "membership")
                        seen.add(ijk)
                        if name == "angle":
                            values = read("Bdd")
                            fields = ("linear", "ka", "theta")
                        else:
                            t, a, b, c, d = read("5d")
                            values = (t, a, b, c, d) if i < k else (t, b, a, d, c)
                            fields = ("theta", "r0", "r0", "kba", "kba")
                        for field, v, ref in zip(fields, values, group[ijk], strict=True):
                            check(field, v, ref)
                require(read("B") == (int(not absent),), "missing")
                if absent:
                    continue
                for name, terms in zip(names, expected, strict=True):
                    for idx, (got, (ref, scale)) in enumerate(
                        zip(read(f"{len(terms)}d"), terms, strict=True)
                    ):
                        ijk = idx
                        check(
                            name + ("Total", "Heavy", "Gradient")[min(idx, 2)],
                            got,
                            ref,
                            2e-10,
                            scale,
                        )
                    counts["fields"] += 1
                    counts["components"] += 3 * n
        require(not stream.read(1) and digest(raw) == capture, "capture changed")
    return dict(
        counts=dict(counts),
        maxima=dict(maxima),
        missing=missing,
        capture=capture,
        reference=digest(path),
        rdkit=rdBase.rdkitVersion,
        checker=digest(Path(__file__)),
    )


if __name__ == "__main__":
    print(json.dumps(analyze(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
