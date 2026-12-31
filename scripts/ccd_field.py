"""Recompose the public field from the independent isolated calculations."""

from collections import Counter, defaultdict
from contextlib import ExitStack
from decimal import localcontext
from functools import lru_cache
import json
import math
from pathlib import Path
import struct
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as helpers
import ccd_angles as angles
import ccd_bond_charge as bc
import ccd_quartet as quartet
import ccd_vdw as vdw
import vdw_grid as grid
from ccd_vdw_input import rows, require, digest


def combine(fields):
    require(len(fields) == 7, "families")
    return [
        (math.fsum(x for x, _ in terms), math.fsum(s for _, s in terms))
        for terms in zip(*fields, strict=True)
    ]


def factor(terms):
    m = max(x for x, _ in terms[2:]) * 0.1
    require(abs(m - 10) > 1.0e-8, "scale threshold")
    if m <= 10:
        return 0.1
    extra = 0.1
    while m * extra > 10:
        require(m * extra - 10 > 1.0e-8, "halving threshold")
        extra /= 2
    require(10 - m * extra > 1.0e-8, "halving threshold")
    return 0.1 * extra


def reference(row, lookup):
    atoms = row["atoms"]
    if any(None in x[3:] for x in atoms):
        return None
    types, _, pairs = vdw.reference(row, lookup)
    t, _, pair = bc.reference(row)
    u, bends, _ = angles.parameters(row)
    v, quads = quartet.parameters(row)
    require(t == u == v == types, "reference types")
    require(all(x[0] < min(100, 100 * x[1]) for x in pairs.values()), "default coverage")
    shared = [vdw.totals(atoms, pair["bond"])]
    shared.extend(angles.totals(atoms, b) for b in bends)
    shared.extend(quartet.totals(atoms, q)[0] for q in quads)
    fields = []
    for electro, cutoff in (("default", 100), ("local", 4)):
        selected = {k: x for k, x in pairs.items() if x[0] < cutoff}
        fields.append(
            combine([*shared, vdw.totals(atoms, pair[electro]), vdw.totals(atoms, selected)])
        )
    mol, p, _ = vdw.topology(row)
    c = Chem.Conformer(len(atoms))
    for j, a in enumerate(atoms):
        c.SetAtomPosition(j, a[3:])
    mol.AddConformer(c)
    ff = helpers.MMFFGetMoleculeForceField(mol, p, nonBondedThresh=100.0)
    return types, fields, (ff.CalcEnergy(), *ff.CalcGrad())


class Scores:
    def __init__(self):
        self.counts = Counter()
        self.maxima = {}
        self.records = defaultdict(set)

    def compare(self, key, name, idx, got, term):
        ref, scale = term
        err = abs(got - ref) / scale
        require(math.isfinite(err), "nonfinite " + key)
        self.counts[name] += 1
        if err > self.maxima.get(name, [-1])[0]:
            self.maxima[name] = [err, key, idx, got, ref]
        if err >= 2.0e-10:
            self.counts[name + "Outside"] += 1
            self.records[name].add(key)

    def report(self):
        return dict(
            checks=dict(self.counts),
            outside={name: len(ids) for name, ids in self.records.items()},
            maxima=self.maxima,
        )


def check(stream, row, ref, scores):
    def read(fmt):
        spec = ">" + fmt
        return struct.unpack(spec, stream.read(struct.calcsize(spec)))

    key = row["id"]
    n = len(row["atoms"])
    for rev in range(2):
        require(
            stream.read(read("H")[0]) == key.encode("ascii") and read("Bi") == (rev, n), "header"
        )
        types = read(f"{n}i")
        require(read("B") == (int(ref is not None),), "present")
        if ref is None:
            _, p, _ = vdw.topology(row)
            require(types == tuple(p.GetMMFFAtomType(i) for i in range(n)), "absent types")
            continue
        require(types == ref[0], "types")
        for name, terms in zip(("default", "local"), ref[1], strict=True):
            total, heavy, scale = read("ddd")
            require(scale > 0 and math.isfinite(scale), "scale")
            scores.compare(key, name + "Total", 0, total, terms[0])
            scores.compare(key, name + "Heavy", 1, heavy, terms[1])
            scores.compare(key, name + "Scale", 2, scale, (factor(terms), 1.0))
            for i, (g, t) in enumerate(zip(read(f"{3*n}d"), terms[2:], strict=True)):
                scores.compare(key, name + "Gradient", i, g / scale, t)


def analyze(path, files):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    with localcontext() as ctx:
        ctx.prec = 64
        params = grid.parameters()

    @lru_cache(None)
    def lookup(a, b):
        with localcontext() as ctx:
            ctx.prec = 64
            return tuple(map(float, grid.pair(params[a], params[b])))

    records = 0
    hist = Counter()
    rdk = Scores()
    scores = {name: Scores() for name in files}
    hashes = {name: digest(file) for name, file in files.items()}
    with ExitStack() as stack:
        streams = {name: stack.enter_context(file.open("rb")) for name, file in files.items()}
        for row in rows(path):
            ref = reference(row, lookup)
            if ref:
                records += 1
                _, fields, obs = ref
                for idx, (x, t) in enumerate(zip(obs, [fields[0][0], *fields[0][2:]], strict=True)):
                    rdk.compare(row["id"], "gradient" if idx else "total", idx, x, t)
                for field in fields:
                    hist[str(factor(field))] += 1
            for name, stream in streams.items():
                check(stream, row, ref, scores[name])
        for name, stream in streams.items():
            require(
                not stream.read(1) and hashes[name] == digest(files[name]), "trailing or changed"
            )
    return dict(
        complete=records,
        scaleHistogram=dict(hist),
        rdkit=rdk.report(),
        java={name: s.report() for name, s in scores.items()},
        reference=digest(path),
        checker=digest(Path(__file__)),
        observations=hashes,
    )


if __name__ == "__main__":
    files = dict(zip(("pin", "master", "union"), map(Path, sys.argv[2:]), strict=True))
    results = analyze(Path(sys.argv[1]), files)
    print(json.dumps(results, sort_keys=True, indent=2))
    sys.exit(
        int(
            bool(results["rdkit"]["outside"] or any(s["outside"] for s in results["java"].values()))
        )
    )
