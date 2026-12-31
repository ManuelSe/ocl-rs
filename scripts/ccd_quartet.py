"""Four-atom force terms by projection, with diagnostics for two prior reports."""

from collections import Counter, defaultdict
from itertools import combinations
import math
import json
from pathlib import Path
import struct
import sys

from rdkit import rdBase
from ccd_vdw import topology
from ccd_angles import cross
from ccd_vdw_input import rows, require, digest


def parameters(row):
    m, p, adj = topology(row)
    types = tuple(p.GetMMFFAtomType(i) for i in range(len(adj)))
    torsions = {}
    planes = {}
    for j, near in enumerate(adj):
        if len(near) == 3:
            for i, k in combinations(sorted(near), 2):
                (l,) = near - {i, k}
                planes[i, j, k, l] = (p.GetMMFFOopBendParams(m, i, j, k, l) or 0.0,)
        for k in near:
            if j >= k:
                continue
            for i in near - {k}:
                for l in adj[k] - {j}:
                    key = (i, j, k, l)
                    a = p.GetMMFFTorsionParams(m, *key)
                    if a and max(map(abs, a[1:])) > 0.001:
                        torsions[min(key, key[::-1])] = a[1:]
    return types, (torsions, planes)


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


def scale(a, k):
    return tuple(x * k for x in a)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def proj(a, t):
    return sub(a, scale(t, dot(a, t)))


def norm(a):
    r = math.hypot(*a)
    require(r > 0 and math.isfinite(r), "singular")
    return r, scale(a, 1 / r)


def interaction(xyz, key, params):
    i, j, k, l = key
    x = sub(xyz[i], xyz[j])
    z = sub(xyz[k], xyz[j])
    if len(params) == 1:
        if not params[0]:
            return 0.0, ((0.0, 0.0, 0.0),) * 4, False
        rn, n = norm(cross(x, z))
        rl, y = norm(sub(xyz[l], xyz[j]))
        sn = dot(n, y)
        cs = math.hypot(*cross(n, y))
        require(cs > 0, "orthogonal")
        angle = math.atan2(sn, cs)
        factor = 143.9325 * params[0] * angle
        gn = scale(proj(y, n), factor / (cs * rn))
        gi = cross(z, gn)
        gk = cross(gn, x)
        gl = scale(proj(n, y), factor / (cs * rl))
        gj = scale(add(add(gi, gk), gl), -1)
        return 0.5 * factor * angle, (gi, gj, gk, gl), False
    y = sub(xyz[l], xyz[k])
    r, t = norm(z)
    a, u = norm(proj(x, t))
    b, v = norm(proj(y, t))
    require(min(a, b) * r > 1e-5, "near axis")
    c = dot(u, v)
    v1, v2, v3 = params
    e = 0.5 * (v1 * (1 + c) + 2 * v2 * (1 - c * c) + v3 * (1 + 4 * c**3 - 3 * c))
    slope = 0.5 * (v1 - 4 * v2 * c + v3 * (12 * c * c - 3))
    du = scale(proj(v, u), slope / a)
    dv = scale(proj(u, v), slope / b)
    gi = proj(du, t)
    gl = proj(dv, t)
    dt = add(
        add(scale(du, dot(x, t)), scale(x, dot(du, t))),
        add(scale(dv, dot(y, t)), scale(y, dot(dv, t))),
    )
    gz = scale(proj(dt, t), -1 / r)
    gj = scale(add(gi, gz), -1)
    gk = sub(gz, gl)
    return e, (gi, gj, gk, gl), math.hypot(*cross(u, v)) < 1e-5


def totals(atoms, pairs):
    xyz = [a[3:] for a in atoms]
    acc = [[] for _ in range(2 + 3 * len(atoms))]
    near = set()
    for key, params in pairs.items():
        e, grads, planar = interaction(xyz, key, params)
        acc[0].append(e)
        if all(atoms[t][0] != 1 for t in key):
            acc[1].append(e)
        for idx, g in zip(key, grads, strict=True):
            if planar:
                near.add(idx)
            for i, v in enumerate(g):
                acc[2 + 3 * idx + i].append(v)
    return [(math.fsum(t), max(1, math.fsum(map(abs, t)))) for t in acc], near


def analyze(path, raw):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    counts = Counter()
    maxima = defaultdict(float)
    capture = digest(raw)
    missing = {}
    issues = defaultdict(list)
    with raw.open("rb") as stream:

        def read(fmt):
            spec = ">" + fmt
            return struct.unpack(spec, stream.read(struct.calcsize(spec)))

        for row in rows(path):
            key = row["id"]
            types, groups = parameters(row)
            n = len(types)
            counts["records"] += 1
            counts["atoms"] += n
            counts["inactivePlanes"] += sum(x[0] == 0 for x in groups[1].values())
            absent = sum(None in a[3:] for a in row["atoms"])
            if absent:
                missing[key] = absent
            names = ("torsion", "plane")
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
                    (size,) = read("i")
                    require(size == len(group), f"{key} {name} count {size} != {len(group)}")
                    seen = set()
                    for _ in group:
                        q = read("4i")
                        i, j, k, l = q
                        canonical = (
                            min(q, q[::-1]) if name == "torsion" else (min(i, k), j, max(i, k), l)
                        )
                        require(
                            canonical in group and canonical not in seen,
                            f"{key} membership {canonical}",
                        )
                        seen.add(canonical)
                        values = read("3d" if name == "torsion" else "d")
                        for v, ref in zip(values, group[canonical], strict=True):
                            err = abs(v - ref)
                            require(err < 2e-11, f"{key} {canonical} {name} {v} != {ref}")
                            maxima[name] = max(maxima[name], err)
                require(read("B") == (int(not absent),), "missing")
                if absent:
                    continue
                for name, (terms, near) in zip(names, expected, strict=True):
                    obs = read(f"{len(terms)}d")
                    for idx, (got, (ref, scale)) in enumerate(zip(obs, terms, strict=True)):
                        field = name + ("Total", "Heavy", "Gradient")[min(idx, 2)]
                        err = abs(got - ref) / scale
                        require(math.isfinite(err), "nonfinite")
                        maxima[field] = max(maxima[field], err)
                        if err >= 2e-10:
                            if field == "torsionHeavy" and got == obs[0]:
                                issues["force-019"].append((key, rev, idx))
                            elif field == "torsionGradient" and (idx - 2) // 3 in near:
                                issues["force-004"].append((key, rev, idx))
                            else:
                                raise ValueError(
                                    f"{key} {rev} {field} {idx} {got} != {ref}, error {err}"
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
        mismatches={
            k: dict(examples=v[:5], records=len(set(x[0] for x in v)), observations=len(v))
            for k, v in issues.items()
        },
    )


if __name__ == "__main__":
    result = analyze(*map(Path, sys.argv[1:]))
    print(json.dumps(result, sort_keys=True, indent=2))
    sys.exit(int(bool(result["mismatches"])))
