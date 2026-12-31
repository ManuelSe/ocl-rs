"""Torsion-only field deltas from the static and OCL-specific plus tables."""

from collections import Counter
from itertools import combinations, product
import json
import math
from pathlib import Path
import random
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as helpers

from ccd_quartet import dot, norm, proj, sub, totals
from ccd_vdw_input import require, digest

ROOT = Path("upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/94s")
PANEL = (
    "O=CC1CC1",
    "CC(=O)Nc1ccccc1",
    "CC(=O)Nc1ccco1",
    "CC(=O)Nc1cccs1",
    "CC(=O)Nc1ccsc1",
    "SSc1ccccc1",
    "CSc1ccccc1",
    "C1CC1c1ccccc1",
    "c1ccc(-n2cccc2)cc1",
    "c1ccc(-c2cccs2)cc1",
    "c1ccc(-c2ccc[nH]2)cc1",
    "CCNC=O",
    "CCCC",
)


def table(name, n):
    lines = (ROOT / name).read_text().splitlines()
    rows = {}
    for line in lines[2:]:
        fields = line.split(",")
        key = tuple(map(int, fields[:5]))
        rows[key] = tuple(map(float, fields[5:]))
        require(len(rows[key]) == 3, "triple")
    require(len(rows) == len(lines) - 2 == int(lines[0]) == n, "row count")
    return rows


def prepare(smiles, base, plus):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    p = helpers.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
    z = [a.GetAtomicNum() for a in m.GetAtoms()]
    types = [p.GetMMFFAtomType(i) for i in range(len(z))]
    adj = [{b.GetIdx() for b in a.GetNeighbors()} for a in m.GetAtoms()]
    targets = {k[2:4] for k in plus if plus[k] != base.get(k)}
    changes = {}
    paths = []
    unchanged = 0
    for bond in m.GetBonds():
        j, k = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if types[j] > types[k]:
            j, k = k, j
        pair = types[j], types[k]
        for i, l in product(sorted(adj[j] - {k}), sorted(adj[k] - {j})):
            if i == l:
                continue
            q = i, j, k, l
            paths.append(q)
            if pair not in targets or bond.IsInRing():
                continue
            require(bond.GetBondType() == Chem.BondType.SINGLE, "central bond")
            cls = int(pair in ((37, 39), (37, 63)))
            candidates = [(cls, types[i], *pair, types[l])]
            if pair == (3, 22) and types[i] == 7:
                candidates.append((cls, 7, 3, 22, 0))
            candidates.append((cls, 0, *pair, 0))
            a, b = [next(key for key in candidates if key in rows) for rows in (base, plus)]
            forward = p.GetMMFFTorsionParams(m, *q)
            reverse = p.GetMMFFTorsionParams(m, *q[::-1])
            expected = (cls, *base[a])
            require(
                forward == reverse and (forward == expected or (not forward and not any(base[a]))),
                str((smiles, q, forward, expected)),
            )
            if base[a] == plus[b]:
                unchanged += 1
            else:
                changes[q] = (b, tuple(y - x for x, y in zip(base[a], plus[b], strict=True)))
    Chem.Kekulize(m, clearAromaticFlags=True)
    edges = [
        (b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())) for b in m.GetBonds()
    ]
    return z, types, edges, paths, changes, unchanged


def valid(xyz, paths):
    if any(math.dist(a, b) < 0.3 for a, b in combinations(xyz, 2)):
        return False
    for i, j, k, l in paths:
        _, axis = norm(sub(xyz[k], xyz[j]))
        a, x = norm(proj(sub(xyz[i], xyz[j]), axis))
        b, y = norm(proj(sub(xyz[l], xyz[k]), axis))
        if min(a, b) < 0.25 or abs(dot(x, y)) > 0.9999:
            return False
    return True


def cases(stats):
    rng = random.Random(193807)
    a = table("torsion.csv", 926)
    b = table("torsionPlus.csv", 930)
    keys = {key for key in b if a.get(key) != b[key]}
    require(len(keys) == 11 and a.keys() <= b.keys(), "variants")
    detected = set()
    for s in PANEL:
        z, types, edges, paths, changes, n = prepare(s, a, b)
        stats["unchangedPaths"] += n
        stats["changedPaths"] += len(changes)
        atoms = [[v, 0, 0] for v in z]
        delta = {q: v[1] for q, v in changes.items()}
        for index in range(16):
            while True:
                xyz = [tuple(rng.uniform(-3, 3) for _ in range(3)) for _ in z]
                if valid(xyz, paths):
                    break
                stats["rejectedDraws"] += 1
            points = [row + list(p) for row, p in zip(atoms, xyz, strict=True)]
            expected = totals(points, delta)[0]
            for key in {v[0] for v in changes.values()} - detected:
                reduced = {q: coef for q, (source, coef) in changes.items() if source != key}
                wrong = totals(points, reduced)[0]
                if abs(wrong[0][0] - expected[0][0]) >= 2e-10 * expected[0][1]:
                    detected.add(key)
            row = [
                s,
                index,
                len(z),
                len(edges),
                *z,
                *types,
                *(v for edge in edges for v in edge),
                *(v for p in xyz for v in p),
            ]
            yield row, expected
    require(detected == keys, "undetected override")
    stats["detected"] = len(detected)


def compare(path):
    stats = Counter()
    worst = {}
    examples = {}
    before = digest(path)
    with path.open() as lines:
        for data, expected in cases(stats):
            s, index, n = data[:3]
            for order in ("false", "true"):
                fields = []
                for variant in ("MMFF94s", "MMFF94s+"):
                    row = next(lines, "").split()
                    require(
                        len(row) == 6 + 3 * n and row[:4] == [s, str(index), order, variant],
                        "field identity",
                    )
                    e, factor, *g = map(float, row[4:])
                    require(
                        all(map(math.isfinite, [e, factor, *g])) and factor > 0,
                        "nonfinite or scale",
                    )
                    stats["fields"] += 1
                    if factor != 0.1:
                        stats["unexpectedScale"] += 1
                        examples.setdefault("scale", [s, index, order, variant, factor])
                    fields.append([e, *(v / factor for v in g)])
                for i, (a, b, term) in enumerate(
                    zip(*fields, [expected[0], *expected[2:]], strict=True)
                ):
                    predicted, scale = term
                    error = abs(b - a - predicted) / scale
                    require(math.isfinite(error), "residual")
                    kind = "energy" if i == 0 else "gradient"
                    stats[kind] += 1
                    if error > worst.get(kind, [-1])[0]:
                        worst[kind] = [error, s, index, order, i, b - a, predicted]
                    if error >= 2e-10:
                        stats[kind + "Outside"] += 1
                        examples.setdefault(kind, [s, index, order, i, b - a, predicted])
        require(not lines.readline() and before == digest(path), "trailing or changed")
    return dict(counts=dict(stats), observations=before, worst=worst, failures=examples)


if __name__ == "__main__":
    require(rdBase.rdkitVersion == "2025.09.3", "comparison version")
    if not sys.argv[1:]:
        for row, _ in cases(Counter()):
            print(*row)
    else:
        files = dict(zip(("pin", "master", "union"), map(Path, sys.argv[1:]), strict=True))
        results = {name: compare(path) for name, path in files.items()}
        print(
            json.dumps(
                dict(
                    results=results,
                    rdkit=rdBase.rdkitVersion,
                    checker=digest(Path(__file__)),
                    standard=digest(ROOT / "torsion.csv"),
                    plus=digest(ROOT / "torsionPlus.csv"),
                ),
                sort_keys=True,
                indent=2,
                allow_nan=False,
            )
        )
        sys.exit(int(any(r["failures"] for r in results.values())))
