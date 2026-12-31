"""Independent fixed-frame protein neighbour and carbon contact checks on 3PTB."""

import argparse
from collections import Counter
from itertools import product
import json
import math
import os
from pathlib import Path
import subprocess

from crystal_pose import PDB, CIF, NAMES, source, digest, require


def rotation(index):
    # Each tuple gives the signed input axis for one output component.
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    axes = (x, y, z)
    a, b, c = (axes[(index//8+i) % 3] for i in range(3))
    neg = lambda v: tuple(-t for t in v)
    if index % 8 >= 4:
        a, b = neg(a), neg(b)
    return ((a, b, c), (a, neg(c), b), (a, neg(b), neg(c)), (a, c, neg(b)))[index%4]


def potential(r):
    if r <= 3.4:
        return 20*(1-r/3.4)
    return -.4 * max(0, min(1, (r-3.4)/.2, 5.5-r))


def expected(atoms):
    answers, regimes = {}, Counter()
    for f, fmt in enumerate(("pdb", "cif")):
        receptor, ligand = {}, {}
        for kind, serial, label, res, _, _, element, het, *xyz in atoms:
            if kind != fmt:
                continue
            point = [round(1000*x) for x in xyz]
            if not het:
                receptor[serial] = element, point
            if res == "BEN":
                ligand[label] = point
        for step, j in product(range(-6, 7), range(9)):
            q = ligand[NAMES[j]].copy()
            if step:
                q[(abs(step)-1)%3] += (375 if abs(step)<=3 else 1625) * (1 if step>0 else -1)
            contacts, carbon = [], []
            for serial, (element, point) in receptor.items():
                d = [x-y for x, y in zip(q, point)]
                rr = sum(x*x for x in d)
                if rr <= 5500**2:
                    contacts.append(serial)
                if j < 6 and element == 6 and rr <= 5501**2:
                    r = math.sqrt(rr)
                    require(min(abs(r-t) for t in (3400, 3600, 4500, 5500)) > .01, "corner")
                    carbon.append(tuple(x/1000 for x in d))
                    regimes[sum(r>t for t in (3400, 3600, 4500, 5500))] += 1

            def energy(k=-1, h=0):
                return math.fsum(potential(math.hypot(*(x+(h if i==k else 0)
                                  for i,x in enumerate(d)))) for d in carbon)

            h = 1e-5
            grad = [(energy(k,h)-energy(k,-h))/(2*h) for k in range(3)]
            answers[f, step, j] = sorted(contacts), energy(), grad
    require(all(regimes[k] for k in range(4)), "inactive segment")
    return answers, dict(sorted(regimes.items()))


def check(rows, answers):
    frames = [rotation(r) for r in range(24)]
    require(len(set(frames)) == 24, "rotation repeats")
    de = dg = 0
    pairs = 0
    it = iter(rows)
    for f, r, rev, step, j in product(range(2), range(24), (False, True), range(-6,7), range(9)):
        row = next(it, None)
        require(row and row[:5] == [f, r, rev, step, j] and len(row)==8, "row order")
        sites, e, g = answers[f, step, j]
        require(row[5] == sites, "contact membership")
        pairs += len(sites)
        err = abs(row[6]-e)
        require(err <= 1e-11, "carbon energy")
        de = max(de, err)
        require(len(row[7]) == 3, "gradient shape")
        for axis, actual in zip(frames[r], row[7]):
            err = abs(math.sumprod(axis, g)+.125-actual)
            require(err <= 1e-7, "carbon derivative")
            dg = max(dg, err)
    require(next(it, None) is None, "extra row")
    return dict(queries=len(rows), contacts=pairs, max_energy_error=de, max_gradient_error=dg)


def controls(rows, answers):
    first = rows[0]
    sites, energy, g = first[5:]
    for field, value in [(0, 1), (5, sites[1:]), (6, -energy), (7, g[:2]),
                         (7, [.25-x for x in g]), (7, [x-.125 for x in g]),
                         (7, g[1:]+g[:1]), (5, sites+[sites[-1]])]:
        wrong = first.copy()
        wrong[field] = value
        try:
            check([wrong, *rows[1:]], answers)
        except ValueError:
            continue
        raise ValueError("damage survived")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "output", "gson", "pin", "master", "combined"):
        parser.add_argument(arg, type=Path)
    opts = parser.parse_args()
    pdb, cif = (opts.archive / f"3PTB.{fmt}" for fmt in ("pdb", "cif"))
    atoms, _ = source(pdb, cif)
    answers, regimes = expected(atoms)
    root = Path.cwd()
    probe = root / "validation/differential/CrystalContacts.java"
    require(digest(opts.pin) == json.loads((root / "reports/ccd.json").read_text())["jar"], "pin")
    out = opts.output
    out.mkdir(parents=True, exist_ok=False)
    summary = dict(pdb=PDB, cif=CIF, comparator=digest(Path(__file__)), probe=digest(probe),
                   gson=digest(opts.gson), controls=8, segments=regimes, builds={})
    cp = os.pathsep.join([str(opts.pin), str(opts.gson)])
    subprocess.run(["javac", "-proc:none", "-cp", cp, "-d", out, probe], timeout=60, check=True)
    for name in ("pin", "master", "combined"):
        library = getattr(opts, name)
        cp = os.pathsep.join(map(str, (out, library, opts.gson)))
        for flag in ("-ea", "-da"):
            target = out / f"{name}{flag}.jsonl"
            with target.open("wb") as stream:
                subprocess.run(["java", flag, "-Xmx256m", "-cp", cp, "CrystalContacts", pdb, cif],
                               check=True, timeout=120, stdout=stream)
        require(digest(target) == digest(out / f"{name}-ea.jsonl"), "assertion replay")
        records = list(map(json.loads, target.read_text().splitlines()))
        result = check(records, answers)
        controls(records, answers)
        summary["builds"][name] = dict(jar=digest(library), capture=digest(target), **result)
        print(name, result, flush=True)
    require(len({b["capture"] for b in summary["builds"].values()}) == 1, "build replay")
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
