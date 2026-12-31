"""Evaluate 3HS4 poses in the receptor frame with independent CCD graph assignments."""

import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from zinc_capture import conditions, digest, require, label

NAMES = "C1 C2 C3 C4 N1 N2 N3 N4 O1 O2 O3 S1 S2".split()
NUM = {"C": 6, "N": 7, "O": 8, "S": 16}


def archive_data(folder):
    lig = defaultdict(dict)
    other = {}
    for line in (folder / "3HS4.pdb").read_text().splitlines():
        if not line.startswith("HETATM"):
            continue
        name = line[12:16].strip()
        residue = line[17:20].strip()
        pos = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
        if residue == "AZM":
            row = lig[int(line[22:26])]
            require(name not in row and line[21] == "A" and line[76:78].strip() == name[0], "site")
            row[name] = pos
        require(pos not in other, "overlap")
        other[pos] = residue
    require(
        set(lig) == {701, 702, 703} and all(set(v) == set(NAMES) for v in lig.values()), "copies"
    )
    (zn,) = [xyz for xyz, r in other.items() if r == "ZN"]
    require(round(math.dist(zn, lig[701]["N1"]), 2) == 1.94, "link")
    edges = {k: {} for k in NAMES}
    for line in (folder / "AZM.cif").read_text().splitlines():
        words = line.split()
        if len(words) != 7 or words[0] != "AZM" or words[1] not in edges or words[2] not in edges:
            continue
        a, b, w = words[1:4]
        require(b not in edges[a], "duplicate CCD edge")
        edges[a][b] = edges[b][a] = {"SING": 1, "DOUB": 2}[w]
    require(sum(map(len, edges.values())) == 26, "CCD count")
    return lig, zn, other, edges


def point(atom, frame):
    x, y, z = atom[3:]
    require(all(map(math.isfinite, (x, y, z))), "nonfinite")
    return (x, y, z) if frame == "cif" else (x, -y, -z)


def match(graph, charge, frame, edges, explicit):
    atoms, bonds = graph
    require(len(atoms) == len(bonds) == (19 + charge if explicit else 13), "size")
    adj = [{} for _ in atoms]
    for i, j, w in bonds:
        require(
            0 <= i < len(atoms)
            and 0 <= j < len(atoms)
            and i != j
            and w in (1, 2)
            and i not in adj[j],
            "edge",
        )
        adj[i][j] = adj[j][i] = w
    coords = [point(a, frame) for a in atoms]
    choices = defaultdict(list)
    for i, (z, q, h, *_) in enumerate(atoms):
        if z == 1:
            require(
                q == h == 0 and list(adj[i].values()) == [1] and atoms[next(iter(adj[i]))][0] != 1,
                "H",
            )
            continue
        require(not explicit or h == 0, "implicit H")
        hs = h + sum(atoms[j][0] == 1 for j in adj[i])
        env = sorted((atoms[j][0], w) for j, w in adj[i].items() if atoms[j][0] != 1)
        for k in NAMES:
            if (z, q, hs) == (
                NUM[k[0]],
                charge if k == "N1" else 0,
                {"C4": 3, "N1": 2 + charge, "N4": 1}.get(k, 0),
            ) and env == sorted((NUM[j[0]], w) for j, w in edges[k].items()):
                choices[k].append(i)
    order = sorted(NAMES, key=lambda k: len(choices[k]))

    def visit(assigned):
        if len(assigned) == 13:
            yield assigned
            return
        k = order[len(assigned)]
        for i in choices[k]:
            if i not in assigned.values() and all(
                adj[i].get(j) == edges[k].get(t) for t, j in assigned.items()
            ):
                yield from visit({**assigned, k: i})

    first, second = list(visit({}))
    require({k for k in NAMES if first[k] != second[k]} == {"O1", "O2"}, "symmetry")
    return [{k: coords[v] for k, v in a.items()} for a in (first, second)]


def rms(poses, native):
    return min(
        math.sqrt(math.fsum(math.dist(p[k], native[k]) ** 2 for k in NAMES) / 13) for p in poses
    )


def evaluate(rows, case, data):
    build, prep, frame, charge, score, steps = case
    lig, zn, other, edges = data
    require(len(rows) > 0, "empty capture")
    if rows[-1][0] == "error":
        require(len(rows[-1]) == 3, "error shape")
        return dict(error=rows[-1][1:], missing=4)
    require(
        len(rows) >= 4
        and rows[0][:4] == ["input", charge, score, steps]
        and rows[1][0] == "protein",
        "header",
    )
    ref, query = rows[0][4:]
    require(rms(match(ref, charge, frame, edges, False), lig[701]) == 0, "reference")
    match(query, charge, frame, edges, False)
    require(rows[2] == ["retained", True, ref, query], "mutated input")
    atoms, bonds = rows[1][1]
    (z,) = [i for i, a in enumerate(atoms) if a[0] == 30]
    positions = [point(a, frame) for a in atoms]
    require(positions[z] == zn, "Zn position")
    included = Counter(other[p] for p in positions if p in other)
    neighbours = sum(z in edge[:2] for edge in bonds)
    if prep == "isolated":
        require(included == {"ZN": 1} and atoms[z][1] == 2 and neighbours == 0, "isolated ion")
    site = dict(native=dict(included), charge=atoms[z][1], degree=neighbours, atoms=len(atoms))
    require(rows[-1] == ["done", len(rows) - 4] and len(rows) <= 8, "count")
    poses = []
    for kind, value, terms, g in rows[3:-1]:
        require(kind == "pose" and math.isfinite(value), "pose")
        require(not poses or value >= poses[-1]["score"], "order")
        if score == "CHEMPLP":
            require(
                isinstance(terms, dict)
                and "METAL" in terms
                and all(map(math.isfinite, terms.values())),
                "terms",
            )
        else:
            require(terms is None, "unexpected terms")
        assignments = match(g, charge, frame, edges, True)
        distance = math.dist(assignments[0]["N1"], zn)
        poses.append(
            dict(
                score=value,
                terms=terms,
                rmsd=rms(assignments, lig[701]),
                wrong=min(rms(assignments, lig[i]) for i in (702, 703)),
                distance=distance,
                error=abs(distance - math.dist(lig[701]["N1"], zn)),
            )
        )
    return dict(site=site, poses=poses, missing=4 - len(poses))


def summarize(cases):
    best = [min(p, key=lambda v: v["rmsd"]) for p in cases if p]
    top = [p[0] for p in cases if p]
    return dict(
        firstWithin=sum(v["rmsd"] <= 2 for v in top),
        bestWithin=sum(v["rmsd"] <= 2 for v in best),
        closer=sum(a["rmsd"] < b["rmsd"] for a, b in zip(best, top, strict=True)),
        firstZn=sum(v["error"] <= 0.5 for v in top),
        firstBoth=sum(v["rmsd"] <= 2 and v["error"] <= 0.5 for v in top),
        firstMedian=median(v["rmsd"] for v in top) if top else None,
        nearestOther=min((v["wrong"] for p in cases for v in p), default=None),
        searches=len(cases),
        poses=sum(map(len, cases)),
    )


def analyze(folder, out):
    data = archive_data(folder)
    capture = json.loads((out / "captures.json").read_text())
    require(set(capture["records"]) == {label(c) for c in conditions()}, "inventory")
    for src in [
        folder / "3HS4.pdb",
        folder / "3HS4.cif",
        folder / "AZM.cif",
        Path(__file__).with_name("zinc_capture.py"),
        Path(__file__).resolve().parents[1] / "validation/ensembles/ZincPose.java",
        Path("scripts/ccd_sketch.py"),
    ]:
        require(digest(src) == capture["inputs"][src.name], "source")
    cases = {}
    groups = defaultdict(list)
    for args in conditions():
        key = label(args)
        src = out / (key + ".jsonl")
        require(digest(src) == capture["records"][key], "digest")
        row = evaluate(list(map(json.loads, src.read_text().splitlines())), args[:-2], data)
        name = label(args[:-2])
        if name in cases:
            require(
                row == cases[name]
                and capture["records"][key] == capture["records"][name + "-ea-1"],
                "replay " + name,
            )
            continue
        cases[name] = row
        if "error" not in row and row["site"]["native"] == {"ZN": 1}:
            for category in (
                "all",
                args[0],
                args[1],
                args[2],
                "charge" + str(args[3]),
                args[4],
                "steps" + str(args[5]),
            ):
                groups[category].append(row["poses"])
    return dict(
        builds=capture["builds"],
        inputs=capture["inputs"],
        manifest=digest(out / "captures.json"),
        checker=digest(Path(__file__)),
        summary={k: summarize(v) for k, v in groups.items()},
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(analyze(*map(Path, sys.argv[1:])), indent=2, sort_keys=True, allow_nan=False))
