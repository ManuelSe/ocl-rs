"""Explicit development coordinates, graph distance exclusions and pair derivatives."""

from collections import Counter, defaultdict
from decimal import localcontext
from functools import lru_cache
import json
import math
from pathlib import Path
import struct
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as ff
from ccd_vdw_input import rows, require, digest
from vdw_grid import pair, parameters


def topology(row):
    m = Chem.RWMol()
    adjacent = [set() for a in row["atoms"]]
    for z, *_ in row["atoms"]:
        a = Chem.Atom(z)
        a.SetNoImplicit(True)
        m.AddAtom(a)
    for i, j, n in row["bonds"]:
        adjacent[i].add(j)
        adjacent[j].add(i)
        m.AddBond(i, j, (None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)[n])
    Chem.SanitizeMol(m)
    props = ff.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
    require(props is not None, "untyped")
    return m, props, adjacent


def reference(row, lookup):
    m, props, adjacent = topology(row)
    atoms = row["atoms"]
    types = tuple(props.GetMMFFAtomType(i) for i in range(len(atoms)))
    xyz = [p[3:] for p in atoms]
    missing = sum(None in p for p in xyz)
    if missing:
        return types, missing, None
    require(all(math.isfinite(a) for x in xyz for a in x), "coordinates")
    values = {}
    for i, s in enumerate(adjacent):
        for j in range(i):
            if j in s or s & adjacent[j]:
                continue
            dx = [a - b for a, b in zip(xyz[i], xyz[j], strict=True)]
            r = math.hypot(*dx)
            require(r > 0, "coincident pair")
            require(min(abs(r - k) for k in (4, 100)) > 1.0e-13, "near cutoff")
            a, e = lookup(types[i], types[j])
            _, _, b, f = props.GetMMFFVdWParams(i, j)
            require(abs(a - b) < 2e-14 and abs(e - f) < 2e-14, "RDKit and table")
            x = r / a
            u = (1.07 / (x + 0.07)) ** 7
            v = 1.12 / (x**7 + 0.12)
            energy = e * u * (v - 2)
            derivative = (-7 * e * u / a) * ((v - 2) / (x + 0.07) + v * x**6 / (x**7 + 0.12))
            values[j, i] = (r, a, e, energy, [derivative * t / r for t in dx])
    return types, 0, values


def totals(atoms, subset):
    terms = [[] for _ in range(2 + len(atoms) * 3)]
    for (j, i), (_, _, _, e, grad) in subset.items():
        terms[0].append(e)
        if atoms[i][0] != 1 and atoms[j][0] != 1:
            terms[1].append(e)
        for d, x in enumerate(grad):
            terms[2 + 3 * i + d].append(x)
            terms[2 + 3 * j + d].append(-x)
    return [(math.fsum(t), max(1, math.fsum(map(abs, t)))) for t in terms]


def analyze(path, raw):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    with localcontext() as context:
        context.prec = 64
        params = parameters()

    @lru_cache(None)
    def lookup(a, b):
        with localcontext() as ctx:
            ctx.prec = 64
            return tuple(map(float, pair(params[a], params[b])))

    counts = Counter()
    missing = {}
    maxima = defaultdict(float)
    observed = set()
    types_seen = set()
    capture = digest(raw)
    with raw.open("rb") as stream:

        def unpack(fmt):
            spec = ">" + fmt
            return struct.unpack(spec, stream.read(struct.calcsize(spec)))

        for row in rows(path):
            key = row["id"]
            types, absent, pairs = reference(row, lookup)
            n = len(types)
            types_seen.update(types)
            counts["records"] += 1
            counts["atoms"] += n
            if absent:
                missing[key] = absent
            expected = {}
            if pairs is not None:
                for c in (4, 100):
                    selected = {k: v for k, v in pairs.items() if v[0] < c}
                    expected[c] = selected, totals(row["atoms"], selected)
                    counts[str(c)] += len(selected)
            for rev in (0, 1):
                (length,) = unpack("H")
                require(
                    stream.read(length) == key.encode("ascii") and unpack("Bi") == (rev, n),
                    "header",
                )
                require(unpack(f"{n}i") == types, "types " + key)
                require(unpack("B") == (int(not absent),), "missing status")
                for cutoff, (subset, terms) in expected.items():
                    require(unpack("ii") == (cutoff, len(subset)), "pairs " + key)
                    seen = set()
                    for _ in subset:
                        i, j, a, e = unpack("iidd")
                        ij = tuple(sorted((i, j)))
                        require(ij in subset and ij not in seen, "membership")
                        seen.add(ij)
                        observed.add(tuple(sorted((types[i], types[j]))))
                        for name, t, ref in zip(
                            ("radius", "depth"), (a, e), subset[ij][1:3], strict=True
                        ):
                            err = abs(t - ref)
                            require(err < 2.0e-14, name + " " + key)
                            maxima[name] = max(maxima[name], err)
                    for idx, (got, (want, scale)) in enumerate(
                        zip(unpack(f"{len(terms)}d"), terms, strict=True)
                    ):
                        name = ("total", "heavy", "gradient")[min(2, idx)]
                        err = abs(got - want) / scale
                        require(err < 1e-11, f"{key} {rev} {cutoff} {idx} {err}")
                        maxima[name] = max(maxima[name], err)
                    counts["components"] += 3 * n
                    counts["fields"] += 1
        require(not stream.read(1) and digest(raw) == capture, "capture changed")
    return dict(
        counts=dict(counts),
        types=sorted(types_seen),
        typePairs=len(observed),
        maxima=dict(maxima),
        missing=missing,
        capture=capture,
        reference=digest(path),
        rdkit=rdBase.rdkitVersion,
        checker=digest(Path(__file__)),
    )


if __name__ == "__main__":
    print(json.dumps(analyze(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
