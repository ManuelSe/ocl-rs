"""Post hoc check of gradient scaling, independently of the predicted coefficient changes."""

from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import sys

from d22_diagnostic import energy
from ccd_field import factor, Scores
from plus_fields import Chem, Counter, cases, digest, helpers, prepare, require, table, totals


def differentiate(points, parameters, projected):
    with localcontext() as ctx:
        ctx.prec = 64
        entries = [(key, tuple(map(D.from_float, coeff))) for key, coeff in parameters.items()]
        xyz = [list(map(D.from_float, point)) for point in points]
        maximum = D(0)
        repeat = D(0)
        for i, (value, _) in enumerate(projected[2:]):
            pt = xyz[i // 3]
            k = i % 3
            x = pt[k]
            estimates = []
            for step in (D("1e-12"), D("5e-13")):
                pt[k] = x + step
                right = energy(xyz, entries)
                pt[k] = x - step
                left = energy(xyz, entries)
                pt[k] = x
                estimates.append((right - left) / (2 * step))
            maximum = max(maximum, abs(estimates[1] - D.from_float(value)))
            repeat = max(repeat, abs(estimates[1] - estimates[0]))
        return float(maximum), float(repeat)


def check(files):
    base = table("torsion.csv", 926)
    plus = table("torsionPlus.csv", 930)
    measurements = {k: iter(path.read_text().splitlines()) for k, path in files.items()}
    scores = {k: Scores() for k in files}
    rare = []
    for data, _ in cases(Counter()):
        s, i, n = data[:3]
        z, _, _, paths, changes, _ = prepare(s, base, plus)
        mol = Chem.AddHs(Chem.MolFromSmiles(s))
        p = helpers.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
        xyz = list(zip(*[iter(data[-3 * n :])] * 3, strict=True))
        atoms = [[a, 0, 0, *point] for a, point in zip(z, xyz, strict=True)]
        for variant in ("MMFF94s", "MMFF94s+"):
            params = {}
            for path in paths:
                t = p.GetMMFFTorsionParams(mol, *path)
                if variant == "MMFF94s+" and path in changes:
                    params[path] = plus[changes[path][0]]
                elif t:
                    params[path] = t[1:]
            terms = totals(atoms, params)[0]
            scale = factor(terms)
            if scale != 0.1:
                delta, repeat = differentiate(xyz, params, terms)
                rare.append(
                    dict(
                        smiles=s,
                        index=i,
                        variant=variant,
                        scale=scale,
                        maximum=max(v for v, _ in terms[2:]),
                        decimalError=delta,
                        stepDifference=repeat,
                    )
                )
            if variant == "MMFF94s":
                static = (terms, scale)
        for order in ("false", "true"):
            for variant, (values, actual_scale) in (
                ("MMFF94s", static),
                ("MMFF94s+", (terms, scale)),
            ):
                for k, stream in measurements.items():
                    parts = next(stream).split()
                    require(
                        parts[:4] == [s, str(i), order, variant] and len(parts) == 6 + 3 * n,
                        "order",
                    )
                    e, observed, *g = map(float, parts[4:])
                    key = f"{s}/{i}/{order}/{variant}"
                    scores[k].compare(key, "energy", 0, e, values[0])
                    scores[k].compare(key, "scale", 0, observed, (actual_scale, 1.0))
                    for j, (v, expected) in enumerate(zip(g, values[2:], strict=True)):
                        scores[k].compare(key, "gradient", j, v / observed, expected)
                        scores[k].compare(
                            key,
                            "scaled",
                            j,
                            v,
                            (expected[0] * actual_scale, expected[1] * actual_scale),
                        )
    require(all(next(stream, None) is None for stream in measurements.values()), "trailing")
    return dict(
        rare=rare,
        java={k: v.report() for k, v in scores.items()},
        checker=digest(Path(__file__)),
        inputs={k: digest(v) for k, v in files.items()},
    )


if __name__ == "__main__":
    paths = dict(zip(("pin", "master", "union"), map(Path, sys.argv[1:]), strict=True))
    result = check(paths)
    print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))
    sys.exit(int(any(v["outside"] for v in result["java"].values())))
