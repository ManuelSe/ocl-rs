"""Check MMFF94 stretches, attenuated site charges and Cartesian derivatives."""

from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import struct
import sys

from rdkit import rdBase
from ccd_vdw_input import rows, require, digest
import ccd_vdw
from ccd_vdw import topology, totals


def distance(xyz, i, j):
    dx = [x - y for x, y in zip(xyz[i], xyz[j], strict=True)]
    r = math.hypot(*dx)
    require(math.isfinite(r) and r > 0, "coincident or invalid")
    return r, [x / r for x in dx]


def reference(row):
    m, p, adj = topology(row)
    atoms = row["atoms"]
    types = tuple(p.GetMMFFAtomType(i) for i in range(len(atoms)))
    xyz = [a[3:] for a in atoms]
    absent = sum(None in x for x in xyz)
    stretches = {}
    for a, b, _ in row["bonds"]:
        j, i = sorted((a, b))
        kind, k, r0 = p.GetMMFFBondStretchParams(m, i, j)
        if absent:
            stretches[j, i] = (kind, k, r0, None, None)
            continue
        r, direction = distance(xyz, i, j)
        x = r - r0
        e = 143.9325 * k * (x * x / 2 - x**3 + 7 * x**4 / 6)
        dr = 143.9325 * k * (x - 3 * x * x + 14 * x**3 / 3)
        stretches[j, i] = (kind, k, r0, e, [dr * d for d in direction])
    fields = {"bond": stretches}
    if absent:
        return types, absent, fields
    q = [p.GetMMFFPartialCharge(i) for i in range(len(atoms))]
    require(all(math.isfinite(x) and abs(abs(x) - 1e-5) > 1e-13 for x in q), "charge threshold")
    charged = [i for i, x in enumerate(q) if abs(x) > 1e-5]
    fields.update(default={}, local={})
    for i in charged:
        two = set().union(*(adj[k] for k in adj[i]))
        for j in charged:
            if j >= i:
                break
            if j in adj[i] or j in two:
                continue
            r, direction = distance(xyz, i, j)
            near = bool(two & adj[j])
            for model, cutoff, power in (("default", 100, 1), ("local", 4, 2)):
                require(abs(r - cutoff) > 1e-13, "cutoff ambiguity")
                if r > cutoff:
                    continue
                product = q[i] * q[j] / (2 if model == "local" else 1)
                e = 332.0716 * product * (0.75 if near else 1) / (r + 0.05) ** power
                fields[model][j, i] = (
                    near,
                    power == 2,
                    product,
                    e,
                    [-power * e * d / (r + 0.05) for d in direction],
                )
    return types, 0, fields


def analyze(path, raw):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    counts = Counter()
    missing = {}
    maxima = defaultdict(float)
    distinct = set()
    capture = digest(raw)
    with raw.open("rb") as stream:

        def read(fmt):
            spec = ">" + fmt
            return struct.unpack(spec, stream.read(struct.calcsize(spec)))

        def check(field, a, b, tol=2e-12, scale=1):
            error = abs(a - b) / scale
            require(error < tol, f"{key} {field}: {a} != {b}")
            maxima[field] = max(maxima[field], error)

        for row in rows(path):
            key = row["id"]
            types, absent, fields = reference(row)
            n = len(types)
            counts["records"] += 1
            counts["atoms"] += n
            if absent:
                missing[key] = absent
            expected = {}
            for model, pairs in fields.items():
                counts[model] += len(pairs)
                if not absent:
                    expected[model] = totals(row["atoms"], pairs)
                if model == "bond":
                    distinct.update(
                        (tuple(sorted((types[i], types[j]))), v[0]) for (i, j), v in pairs.items()
                    )
                else:
                    counts[model + "14"] += sum(v[0] for v in pairs.values())
            for rev in range(2):
                require(
                    stream.read(read("H")[0]) == key.encode("ascii") and read("Bi") == (rev, n),
                    "header",
                )
                require(read(f"{n}i") == types, "types")
                for model, pairs in fields.items():
                    require(read("i") == (len(pairs),), "pair count " + key)
                    seen = set()
                    for _ in pairs:
                        k = tuple(sorted(read("ii")))
                        require(k in pairs and k not in seen, "membership")
                        seen.add(k)
                        rel, u, v, _, _ = pairs[k]
                        if model == "bond":
                            kb, r0 = read("dd")
                            check("kb", kb, u)
                            check("r0", r0, v)
                        else:
                            require(read("BB") == (rel, u), "flags")
                            check(model + "Product", read("d")[0], v)
                    if model == "bond":
                        require(read("B") == (int(not absent),), "missing")
                        if absent:
                            break
                    terms = expected[model]
                    for idx, (got, (want, scale)) in enumerate(
                        zip(read(f"{len(terms)}d"), terms, strict=True)
                    ):
                        check(
                            model + ("Total", "Heavy", "Gradient")[min(idx, 2)],
                            got,
                            want,
                            1e-10,
                            scale,
                        )
                    counts["fields"] += 1
                    counts["components"] += 3 * n
        require(not stream.read(1) and digest(raw) == capture, "capture changed")
    return dict(
        counts=dict(counts),
        distinctStretches=len(distinct),
        maxima=dict(maxima),
        missing=missing,
        capture=capture,
        reference=digest(path),
        rdkit=rdBase.rdkitVersion,
        checker=digest(Path(__file__)),
        shared=digest(Path(ccd_vdw.__file__)),
    )


if __name__ == "__main__":
    print(json.dumps(analyze(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
