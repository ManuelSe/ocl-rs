"""Independent endpoint checks for constrained MMFF94 relaxation."""

from collections import Counter
from contextlib import ExitStack
import json
import math
from pathlib import Path
import struct
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as helpers

from ccd_vdw import topology
from ccd_vdw_input import rows, require, digest

LIMIT = 1e-7


def endpoint(ff, start, final, free):
    require(len(start) == len(final) == len(free) and all(map(math.isfinite, final)), "state")
    for a, b, move in zip(start, final, free, strict=True):
        require(move or a == b, "frozen site moved")
    # The diagonal of the bounding box bounds all interatomic distances.
    require(math.hypot(*(max(final[i::3]) - min(final[i::3]) for i in range(3))) < 100, "cutoff")
    e = ff.CalcEnergy(final)
    gradient = ff.CalcGrad(final)
    require(math.isfinite(e) and all(map(math.isfinite, gradient)), "external field")
    g = [x if f else 0.0 for x, f in zip(gradient, free, strict=True)]
    norm = math.hypot(*g)
    delta = 0.0
    if norm:
        delta = e - ff.CalcEnergy([x - 1e-5 * d / norm for x, d in zip(final, g, strict=True)])
        require(math.isfinite(delta), "trial energy")
    return e, max(map(abs, g)), delta


class Scores:
    def __init__(self):
        self.counts = Counter()
        self.worst = {}
        self.failures = []
        self.orders = {}
        self.descents = {}

    def report(self):
        # A common nonzero status across every launch in one mask can be
        # represented losslessly by its mask, value and count.
        common = {
            name: code
            for name in ("fixed", "free", "heavy")
            for code in (1, 2)
            if self.counts[f"{name}/status{code}"] == 2 * 1797
        }
        rest = [x for x in self.failures if x[2] != "status" or common.get(x[1]) != x[3]]
        return dict(
            counts=self.counts,
            worst=self.worst,
            failures=len(self.failures),
            allStatuses=common,
            individual=rest,
            orders=self.orders,
            descents=self.descents,
        )

    def measure(self, key, name, value):
        require(math.isfinite(value), name)
        if name not in self.worst or value > self.worst[name][0]:
            self.worst[name] = (value, key)

    def check(self, key, name, status, start, end, reference, external):
        require(status in (0, 1, 2), "unknown status")
        self.counts[f"{name}/status{status}"] += 1
        if status:
            self.failures.append([key, name, "status", status])
        if end > start:
            self.failures.append([key, name, "increase", end - start])
        if name == "fixed":
            require(end == start, "all fixed energy")
        e, g, d = external
        for label, error in (("initial", abs(start - reference)), ("final", abs(end - e))):
            self.measure(key, name + "/" + label, error)
            if error > LIMIT:
                self.failures.append([key, name, label, error])
        self.measure(key, name + "/gradient", g)
        self.measure(key, name + "/decrease", d)
        if status == 0 and d > 1e-6:
            self.counts[name + "/downhill"] += 1
            self.descents[key + "/" + name] = d


def observe(stream, row, types, xyz, ff, base, s):
    def read(fmt):
        spec = ">" + fmt
        return struct.unpack(spec, stream.read(struct.calcsize(spec)))

    key = row["id"]
    atoms = row["atoms"]
    n = len(atoms)
    previous = {}
    for rev in range(2):
        require(
            stream.read(read("H")[0]) == key.encode("ascii") and read("Bi") == (rev, n), "header"
        )
        require(
            read(f"{n}i") == types and read("B") == (int(ff is not None),), "types or coordinates"
        )
        if ff is None:
            continue
        for name in ("free", "heavy", "fixed"):
            free = [
                name == "free" or (name == "heavy" and a[0] == 1) for a in atoms for _ in range(3)
            ]
            count, start, status, end = read("idid")
            require(
                count == free.count(False) // 3 and math.isfinite(start) and math.isfinite(end),
                "observation",
            )
            final = list(read(f"{3*n}d"))
            ext = endpoint(ff, xyz, final, free)
            s.check(f"{key}/{rev}", name, status, start, end, base, ext)
            if status == 0:
                if name in previous:
                    diff = abs(end - previous[name])
                    s.measure(key, name + "/order", diff)
                    s.counts[name + "/paired"] += 1
                    if diff > LIMIT:
                        s.orders[key + "/" + name] = diff
                previous[name] = end


def analyze(path, files):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    scores = {k: Scores() for k in files}
    complete = 0
    with ExitStack() as stack:
        streams = {name: stack.enter_context(file.open("rb")) for name, file in files.items()}
        for row in rows(path):
            mol, props, _ = topology(row)
            atoms = row["atoms"]
            types = tuple(props.GetMMFFAtomType(i) for i in range(len(atoms)))
            xyz = [v for a in atoms for v in a[3:]]
            ff = base = None
            if None not in xyz:
                complete += 1
                c = Chem.Conformer(len(atoms))
                for i, a in enumerate(atoms):
                    c.SetAtomPosition(i, a[3:])
                mol.AddConformer(c)
                ff = helpers.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100.0)
                base = endpoint(ff, xyz, xyz, [False] * len(xyz))[0]
            for name, stream in streams.items():
                observe(stream, row, types, xyz, ff, base, scores[name])
        for stream in streams.values():
            require(not stream.read(1), "suffix")
    require(complete == 1797, "complete")
    return dict(
        complete=complete,
        reference=digest(path),
        checker=digest(Path(__file__)),
        observations={k: digest(v) for k, v in files.items()},
        java={k: s.report() for k, s in scores.items()},
    )


if __name__ == "__main__":
    files = dict(zip(("pin", "master", "union"), map(Path, sys.argv[2:]), strict=True))
    result = analyze(Path(sys.argv[1]), files)
    print(json.dumps(result, sort_keys=True, indent=2))
    sys.exit(int(any(s["failures"] for s in result["java"].values())))
