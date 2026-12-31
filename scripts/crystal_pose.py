"""3PTB development study of archive coordinate frames and fixed-pose assignment."""

import argparse
from collections import Counter
from itertools import permutations, product
import json
import math
import os
from pathlib import Path
import subprocess

from ccd_sketch import digest, require

PDB = "288f7954d4d013fa8eab3808e1037e2958e2dcd12c9eca65a3f1014404a9f9a2"
CIF = "d2744dbacfb97ec9b4ff7f5cf4b204418bccf92e46b63130bfebb3916260232f"
NAMES = ("C1", "C2", "C3", "C4", "C5", "C6", "C", "N1", "N2")
ELEMENT = {"C": 6, "N": 7, "O": 8, "S": 16, "CA": 20}
ORDERS = tuple(permutations(range(1, 6)))


def source(pdb, cif):
    require(digest(pdb) == PDB and digest(cif) == CIF, "archive binding")
    expected, ligand = [], {}
    for kind, file in [("pdb", pdb), ("cif", cif)]:
        records = []
        for line in file.read_text().splitlines():
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            if kind == "pdb":
                xyz = [float(line[i:i+8]) for i in (30, 38, 46)]
                serial = int(line[6:11])
                key = [line[12:16].strip(), line[17:20].strip(), line[21], int(line[22:26]),
                       ELEMENT[line[76:78].strip()], line.startswith("HETATM")]
            else:
                # These pinned atom_site records have one row per line and no quoted values.
                f = line.split()
                require(len(f) == 21, "atom_site schema")
                xyz = list(map(float, f[10:13]))
                serial = int(f[1])
                key = [f[3], f[17], f[18], int(f[16]), ELEMENT[f[2]], f[0] == "HETATM"]
            records.append(key + xyz)
            if key[1] == "BEN" and kind == "pdb":
                require(key[0] not in ligand, "duplicate ligand atom")
                ligand[key[0]] = xyz
            if kind == "pdb":
                xyz = [xyz[0], -xyz[1], -xyz[2]]
            expected.append([kind, serial, *key, *xyz])
        require(len(records) == 1701, "entry count")
        if kind == "pdb":
            reference = records
        else:
            require(records == reference, "paired source")
    require(set(ligand) == set(NAMES), "ligand")
    return expected, [ligand[label] for label in NAMES]


def reference(xyz):
    answers = {}
    # Full turns around z in quarter-turn increments, centred on C1.
    for turn, move, step in product(range(4), range(4), range(-4, 5)):
        labels = list(range(9))
        if move == 1:
            labels[1:6] = range(5, 0, -1)
        elif move == 2:
            labels[1], labels[2] = 2, 1
        elif move == 3:
            labels[7], labels[8] = 8, 7
        origin = xyz[0]
        target = []
        for i in labels:
            x, y, z = xyz[i]
            u, v = x - origin[0], y - origin[1]
            a, b = [(u, v), (-v, u), (-u, -v), (v, -u)][turn]
            target.append((origin[0] + a + step / 4, origin[1] + b, z - step / 8))
        cost = [[math.dist(a, b)**2 for b in target] for a in xyz]
        fixed = math.fsum(cost[i][i] for i in (0, 6, 7, 8))
        sums = [math.fsum(cost[i][j] for i, j in enumerate(order, 1)) for order in ORDERS]
        typed = math.sqrt((fixed + min(sums)) / 9)
        graph = math.sqrt((fixed + min(sums[0], sums[-1])) / 9)
        require(typed <= graph, "constraint order")
        answers[turn, move, step] = (typed, graph)
    require(answers[0, 2, 0][0] == 0 < answers[0, 2, 0][1], "graph distinction")
    require(answers[0, 3, 0][0] > 0, "different N roles")
    return answers


def check(rows, atoms, answers):
    for atom in atoms:
        actual = next(rows, None)
        require(actual == atom, f"archive record {atom[0]} {atom[1]} {actual}")
    count = Counter()
    maximum = 0
    for charge in (0, 1):
        for order in (-1, *range(9)):
            tag, i, q, types = next(rows)
            require((tag, i, q) == ("types", max(order, 0), charge), "atom order")
            require(len(types) == 9 and len(set(types)) == 5 and len(set(types[1:6])) == 1,
                    "atom type partition")
            if order < 0:
                continue
            for key, (typed, graph) in answers.items():
                *header, forward, backward = next(rows)
                require(header == ["pose", charge, order, *key], "pose key")
                for value in (forward, backward):
                    error = abs(value - typed)
                    require(error <= 2e-13, "typed pose")
                    maximum = max(maximum, error)
                count["poses"] += 1
                count["strictGap"] += typed + 2e-13 < graph
    require(next(rows, None) is None, "extra output")
    return dict(count, maxError=maximum)


def controls(records, atoms, answers):
    def reject(rows, reason):
        try:
            check(iter(rows), atoms, answers)
        except ValueError as exc:
            require(str(exc).startswith(reason), "control failure")
            return
        raise ValueError("damaged capture accepted")
    for i, col, change, reason in [
        (0, 9, lambda y: -y, "archive record"),
        (1701, 1, lambda serial: serial + 1, "archive record"),
        (3402, 3, lambda types: [types[0]]*9, "atom type partition"),
        (3404, 3, lambda rot: 1, "pose key"),
        (3404, 6, lambda rmsd: 0, "typed pose"),
        (3404, 7, lambda rmsd: rmsd + .01, "typed pose")
    ]:
        damaged = list(records)
        row = records[i].copy()
        row[col] = change(row[col])
        damaged[i] = row
        reject(damaged, reason)
    reject(records + [records[0]], "extra output")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "output", "gson", "pin", "master", "combined"):
        parser.add_argument(arg, type=Path)
    opts = parser.parse_args()
    pdb, cif = (opts.archive / f"3PTB.{fmt}" for fmt in ("pdb", "cif"))
    atoms, xyz = source(pdb, cif)
    answers = reference(xyz)
    root = Path.cwd()
    probe = root / "validation/differential/CrystalPose.java"
    require(digest(opts.pin) == json.loads((root / "reports/ccd.json").read_text())["jar"], "pin")
    out = opts.output
    out.mkdir(parents=True, exist_ok=False)
    summary = dict(pdb=PDB, cif=CIF, comparator=digest(Path(__file__)), probe=digest(probe),
                   gson=digest(opts.gson), controls=7, builds={})
    cp = os.pathsep.join([str(opts.pin), str(opts.gson)])
    subprocess.run(["javac", "-proc:none", "-cp", cp, "-d", out, probe], timeout=60, check=True)
    for name in ("pin", "master", "combined"):
        library = getattr(opts, name)
        cp = os.pathsep.join(map(str, (out, library, opts.gson)))
        for flag in ("-ea", "-da"):
            target = out / f"{name}{flag}.jsonl"
            with target.open("wb") as stream:
                subprocess.run(["java", flag, "-Xmx256m", "-cp", cp, "CrystalPose", pdb, cif],
                               check=True, timeout=120, stdout=stream)
        require(digest(target) == digest(out / f"{name}-ea.jsonl"), "assertion replay")
        records = list(map(json.loads, target.read_text().splitlines()))
        result = check(iter(records), atoms, answers)
        controls(records, atoms, answers)
        summary["builds"][name] = dict(jar=digest(library), capture=digest(target), **result)
        print(name, result, flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
