"""Post hoc isolation of the external gradient disagreement on D22."""

from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as ff

from ccd_quartet import parameters, totals, interaction
from ccd_vdw import topology
from ccd_vdw_input import require, rows, digest


def normal(p, q, r):
    a, b, c = (x - y for x, y in zip(p, q, strict=True))
    u, v, w = (x - y for x, y in zip(r, q, strict=True))
    return b * w - c * v, c * u - a * w, a * v - b * u


def cosine(n, m):
    r = sum(a * a for a in n) * sum(a * a for a in m)
    return sum(a * b for a, b in zip(n, m, strict=True)) / r.sqrt()


def energy(xyz, terms):
    result = D(0)
    for (i, j, k, l), (a, b, c) in terms:
        x = cosine(normal(xyz[i], xyz[j], xyz[k]), normal(xyz[j], xyz[k], xyz[l]))
        result += a * (1 + x) + b * 2 * (1 - x * x) + c * (1 + x * (4 * x * x - 3))
    return result / 2


def audit(path):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    (row,) = [row for row in rows(path) if row["id"] == "D22"]
    m, p, _ = topology(row)
    xyz = [a[3:] for a in row["atoms"]]
    conf = Chem.Conformer(len(xyz))
    for i, point in enumerate(xyz):
        conf.SetAtomPosition(i, point)
    m.AddConformer(conf)
    _, (torsions, _) = parameters(row)
    target, _ = totals(row["atoms"], torsions)
    for kind in ("Bond", "Angle", "StretchBend", "Ele", "VdW", "Oop"):
        getattr(p, "SetMMFF" + kind + "Term")(False)
    f = ff.MMFFGetMoleculeForceField(m, p, nonBondedThresh=100.0)
    require(abs(f.CalcEnergy() - target[0][0]) < 1e-12, "torsion energy")
    delta = [v - x for (v, _), x in zip(target[2:], f.CalcGrad(), strict=True)]
    before = max(map(abs, delta))
    coords = [[D.from_float(x) for x in point] for point in xyz]
    terms = [(key, tuple(map(D.from_float, values))) for key, values in torsions.items()]
    sites = set()
    identified = []
    for (i, j, k, l), params in terms:
        n = normal(coords[i], coords[j], coords[k])
        m2 = normal(coords[j], coords[k], coords[l])
        cos = cosine(n, m2)
        sine = max(D(0), 1 - cos * cos).sqrt()
        if D("1e-10") < sine < D("1e-7"):
            key = (i, j, k, l)
            identified.append([key, str(sine)])
            _, grad, _ = interaction(xyz, key, torsions[key])
            for site, vec in zip(key, grad, strict=True):
                sites.add(site)
                for axis, v in enumerate(vec):
                    delta[3 * site + axis] -= v
    require(len(identified) == 2 and len(sites) == 8, "post hoc subset")
    after = max(map(abs, delta))
    require(after < 1e-13 and before > 1e-8, "residual")
    errors = []
    convergence = []
    for i in sorted(sites):
        for axis in range(3):
            x = coords[i][axis]
            values = []
            for h in (D("1e-12"), D("5e-13")):
                coords[i][axis] = x + h
                plus = energy(coords, terms)
                coords[i][axis] = x - h
                minus = energy(coords, terms)
                coords[i][axis] = x
                values.append((plus - minus) / (2 * h))
            convergence.append(abs(values[1] - values[0]))
            errors.append(abs(float(values[1]) - target[2 + 3 * i + axis][0]))
    require(max(convergence) < D("1e-19") and max(errors) < 1e-13, "Cartesian differences")
    return dict(
        reference=digest(path),
        checker=digest(Path(__file__)),
        rdkit=rdBase.rdkitVersion,
        torsions=len(terms),
        identified=identified,
        before=before,
        after=after,
        components=len(errors),
        convergence=str(max(convergence)),
        error=max(errors),
    )


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 64
        print(json.dumps(audit(Path(sys.argv[1])), sort_keys=True, indent=2))
