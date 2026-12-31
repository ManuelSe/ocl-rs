"""Recompose MMFF94s using independent quartet parameters for the CCD development set."""

from collections import Counter
from contextlib import ExitStack
from decimal import localcontext
from functools import lru_cache
import json
from pathlib import Path
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as helpers

import ccd_field as field
from ccd_vdw_input import digest, require, rows


def static_terms(m, p, adj):
    torsions = {}
    planes = {}
    for j, neighbors in enumerate(adj):
        if len(neighbors) == 3:
            for end in neighbors:
                a, b = sorted(neighbors - {end})
                planes[a, j, b, end] = (p.GetMMFFOopBendParams(m, a, j, b, end) or 0.0,)
        for k in neighbors:
            if k > j:
                for a in neighbors - {k}:
                    for b in adj[k] - {j}:
                        path = (a, j, k, b)
                        values = p.GetMMFFTorsionParams(m, *path)
                        if values and any(abs(v) > 0.001 for v in values[1:]):
                            torsions[min(path, path[::-1])] = values[1:]
    return torsions, planes


def reference(row, lookup, counts, control):
    atoms = row["atoms"]
    if any(None in a[3:] for a in atoms):
        return None
    mol, _, adj = field.vdw.topology(row)
    p = helpers.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    require(p is not None, "untyped static")
    types = tuple(p.GetMMFFAtomType(i) for i in range(len(atoms)))
    t, _, pairs = field.vdw.reference(row, lookup)
    u, _, other = field.bc.reference(row)
    v, bends, _ = field.angles.parameters(row)
    w, ordinary = field.quartet.parameters(row)
    require(t == u == v == w == types, "atom type")
    require(all(x[0] < min(100, 100 * x[1]) for x in pairs.values()), "default coverage")
    changed = static_terms(mol, p, adj)
    delta = []
    for name, before, after in zip(("torsion", "plane"), ordinary, changed, strict=True):
        n = sum(before.get(k) != after.get(k) for k in before.keys() | after.keys())
        counts[name + "Changes"] += n
        counts[name + "Records"] += int(n > 0)
        delta.append(n)
    shared = [field.vdw.totals(atoms, other["bond"])]
    shared.extend(field.angles.totals(atoms, x) for x in bends)
    static = [field.quartet.totals(atoms, x)[0] for x in changed]
    fields = []
    for electro, cutoff in (("default", 100), ("local", 4)):
        selected = {k: x for k, x in pairs.items() if x[0] < cutoff}
        common = [
            *shared,
            field.vdw.totals(atoms, other[electro]),
            field.vdw.totals(atoms, selected),
        ]
        terms = field.combine([*common, *static])
        fields.append(terms)
        if electro == "default" and any(delta):
            wrong = field.combine([*common, *(field.quartet.totals(atoms, x)[0] for x in ordinary)])
            for i, (value, expected) in enumerate(zip(wrong, terms, strict=True)):
                category = "gradient" if i >= 2 else ("total", "heavy")[i]
                control.compare(row["id"], category, i, value[0], expected)
    conformer = Chem.Conformer(len(atoms))
    for i, a in enumerate(atoms):
        conformer.SetAtomPosition(i, a[3:])
    mol.AddConformer(conformer)
    ff = helpers.MMFFGetMoleculeForceField(mol, p, nonBondedThresh=100.0)
    return types, fields, (ff.CalcEnergy(), *ff.CalcGrad())


def analyze(path, files):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    with localcontext() as ctx:
        ctx.prec = 64
        params = field.grid.parameters()

    @lru_cache(None)
    def lookup(a, b):
        with localcontext() as ctx:
            ctx.prec = 64
            return tuple(map(float, field.grid.pair(params[a], params[b])))

    records = 0
    hist = Counter()
    rdk = field.Scores()
    control = field.Scores()
    changes = Counter()
    scores = {name: field.Scores() for name in files}
    hashes = {name: digest(file) for name, file in files.items()}
    with ExitStack() as stack:
        streams = {name: stack.enter_context(file.open("rb")) for name, file in files.items()}
        for row in rows(path):
            ref = reference(row, lookup, changes, control)
            if ref:
                records += 1
                _, fields, obs = ref
                for idx, (x, t) in enumerate(zip(obs, [fields[0][0], *fields[0][2:]], strict=True)):
                    rdk.compare(row["id"], "gradient" if idx else "total", idx, x, t)
                for terms in fields:
                    hist[str(field.factor(terms))] += 1
            for name, stream in streams.items():
                field.check(stream, row, ref, scores[name])
        for name, stream in streams.items():
            require(
                not stream.read(1) and hashes[name] == digest(files[name]), "trailing or changed"
            )
    return dict(
        complete=records,
        changes=dict(changes),
        ordinaryControl=control.report(),
        shared=digest(Path(field.__file__)),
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
