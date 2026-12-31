"""Find the onset of coordinate divergence in selected minimizations."""

import io
import json
from pathlib import Path
import math
import struct
import sys

from ccd_relax import Chem, helpers, topology, digest, rows, require, rdBase

PANEL = {"148": "heavy", "B3P": "heavy", "SHU": "free"}


def read(stream, fmt):
    f = struct.Struct(">" + fmt)
    return f.unpack(stream.read(f.size))


def trace(stream, row, original):
    key = row["id"]
    n = len(row["atoms"])
    xyz = tuple(v for a in row["atoms"] for v in a[3:])
    data = []
    for rev in (0, 1):

        def common(fmt):
            fields = read(stream, fmt)
            require(fields == read(original, fmt), "observer changed result")
            return fields

        head = common(f"H{len(key)}sBi{n}iB")
        require(head[:4] == (len(key), key.encode(), rev, n) and head[-1] == 1, "header")
        for name in ("free", "heavy", "fixed"):
            count, initial, status, end = common("idid")
            expected = {"free": 0, "heavy": sum(a[0] != 1 for a in row["atoms"]), "fixed": n}
            require(count == expected[name], "mask")
            frames = read(stream, "i")[0]
            require(2 <= frames <= 4002, "trace length")
            path = [(read(stream, f"{3*n}d"), read(stream, f"{3*n}d")) for _ in range(frames)]
            for point, gradient in path:
                require(all(map(math.isfinite, point + gradient)), "frame")
                require(
                    all(
                        i == j
                        or name == "free"
                        or (name == "heavy" and row["atoms"][k // 3][0] == 1)
                        for k, (i, j) in enumerate(zip(point, xyz, strict=True))
                    ),
                    "fixed frame",
                )
            last = common(f"{3*n}d")
            require(path[0][0] == xyz and path[-1][0] == last, "endpoints")
            if name == PANEL[key]:
                require(status == 0, "failed minimization")
                data.append((end, path))
    return data


def curvature(ff, xyz, selected, points):
    import numpy as np

    require(np.__version__ == "2.5.5", "numpy")
    x = np.array(xyz)
    basis = np.eye(len(x))[selected]

    def gradient(p):
        # Refresh the distance cache at the gradient argument.
        ff.CalcEnergy(p.tolist())
        return np.array(ff.CalcGrad(p.tolist()))[selected]

    base = ff.CalcEnergy(x.tolist())
    estimates = []
    for h in (1e-4, 1e-5, 1e-6):
        H = np.array([(gradient(x + h * u) - gradient(x - h * u)) / (2 * h) for u in basis])
        require(np.all(np.isfinite(H)), "curvature")
        require(abs(H - H.T).max() < 1e-3, "asymmetric Hessian")
        values, vectors = np.linalg.eigh((H + H.T) * 0.5)
        step = 0.01 * (vectors[:, 0] @ basis)
        if points is not None and h == 1e-5:
            for sign in (0, -1, 1):
                pos = (x + sign * step).tolist()
                points.append((pos, ff.CalcEnergy(pos)))
        changes = sorted(ff.CalcEnergy((x + s * step).tolist()) - base for s in (-1, 1))
        estimates.append(
            dict(
                h=h,
                minimum=float(values[0]),
                maximumAsymmetry=float(abs(H - H.T).max()),
                negative=int((values < -0.01).sum()),
                changes=changes,
            )
        )
    return dict(gradient=float(abs(gradient(x)).max()), estimates=estimates)


def encode(row, points):
    n = len(row["atoms"])
    with io.StringIO() as output:
        for j, (xyz, _) in enumerate(points):
            print(
                f"M{j}",
                n,
                *(v for i, a in enumerate(row["atoms"]) for v in (a[0], *xyz[3 * i : 3 * i + 3])),
                *(v for bond in row["bonds"] for v in bond),
                file=output,
            )

        return output.getvalue().encode("ascii")


def verify(row, points, java):
    n = len(row["atoms"])
    starts = []
    with java.open("rb") as stream:
        for j, (_, energy) in enumerate(points):
            values = []
            for rev in (0, 1):
                header = read(stream, f"H2sBi{n}iB")
                require(
                    header[:4] == (2, f"M{j}".encode(), rev, n) and header[-1] == 1, "displacement"
                )
                for _ in range(3):
                    start = read(stream, f"idid{3*n}d")[1]
                    require(abs(start - energy) < 1e-7, "trial mismatch")
                    values.append(start)
            starts.append(values)
        require(not stream.read(1), "extra")
    return [sorted([x - base for x in pair]) for base, *pair in zip(*starts, strict=True)]


def measure(row, data, trial, replay):
    (e, a), (f, b) = data
    mol, props, _ = topology(row)
    atoms = row["atoms"]
    conf = Chem.Conformer(len(atoms))
    for i, atom in enumerate(atoms):
        conf.SetAtomPosition(i, atom[3:])
    mol.AddConformer(conf)
    ff = helpers.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100.0)
    heavy = PANEL[row["id"]] == "heavy"
    if heavy:
        for i, a0 in enumerate(atoms):
            if a0[0] != 1:
                ff.AddFixedPoint(i)
    ff.Initialize()

    def gap(x, y):
        return max(abs(i - j) for i, j in zip(x, y, strict=True))

    distance = [gap(x[0], y[0]) for x, y in zip(a, b)]
    first = {
        str(t): next((i for i, d in enumerate(distance) if d > t), None)
        for t in (0, 1e-10, 1e-6, 0.01, 0.1)
    }
    checks = []
    for energy, path in data:
        values = [ff.CalcEnergy(list(p)) for p, _ in path]
        require(
            all(map(math.isfinite, values)) and abs(values[-1] - energy) <= 1e-7, "endpoint energy"
        )
        rise = max(v - u for u, v in zip(values, values[1:]))
        for i in range(len(atoms)):
            confpos = path[-1][0][3 * i : 3 * i + 3]
            mol.GetConformer().SetAtomPosition(i, confpos)
        other = helpers.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100.0)
        if heavy:
            for i, a0 in enumerate(atoms):
                if a0[0] != 1:
                    other.AddFixedPoint(i)
        other.Initialize()
        require(abs(other.CalcEnergy() - energy) <= 1e-7, "restart")
        free = [i for i in range(3 * len(atoms)) if not heavy or atoms[i // 3][0] == 1]
        points = [] if row["id"] == "SHU" and len(checks) == 1 else None
        local = curvature(other, path[-1][0], free, points)
        if points is not None:
            if replay is None:
                trial.write_bytes(encode(row, points))
            else:
                require(trial.read_bytes() == encode(row, points), "changed trial")
                local["java"] = verify(row, points, replay)
        code = other.Minimize(maxIts=2000, forceTol=1e-6, energyTol=1e-10)
        checks.append(
            dict(
                frames=len(path),
                curvature=local,
                energy=energy,
                largestIncrease=max(0.0, rise),
                continued=other.CalcEnergy(),
                code=code,
            )
        )
    return dict(
        first=first,
        initialGradientDifference=gap(a[0][1], b[0][1]),
        firstStep=distance[1],
        endpointDifference=gap(a[-1][0], b[-1][0]),
        runs=checks,
    )


def analyze(source, reference, observed, trial, replay=None):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    result = {}
    with reference.open("rb") as original, observed.open("rb") as stream:
        for row in rows(source):
            if row["id"] in PANEL:
                result[row["id"]] = measure(row, trace(stream, row, original), trial, replay)
        require(
            result.keys() == PANEL.keys() and not original.read(1) and not stream.read(1), "inputs"
        )
    return dict(
        results=result,
        source=digest(source),
        reference=digest(reference),
        observed=digest(observed),
        checker=digest(Path(__file__)),
        trial=digest(trial),
        replay=digest(replay) if replay else None,
    )


if __name__ == "__main__":
    print(json.dumps(analyze(*map(Path, sys.argv[1:])), indent=2, sort_keys=True))
