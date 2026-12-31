"""Score archived BEN poses without superposition. Keep strict and interchangeable N sites separate."""

from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import sys

from redock_capture import conditions, label, digest, source, require


def normalized(xyz, frame):
    x, y, z = xyz
    require(all(map(math.isfinite, xyz)), "nonfinite coordinates")
    return (x, y, z) if frame == "cif" else (x, -y, -z)


def ligand(graph, charge, frame, explicit):
    atoms, bonds = graph
    require(len(atoms) == len(bonds) == (17 + charge if explicit else 9), "ligand size")
    adjacent = [{} for _ in atoms]
    for i, j, w in bonds:
        require(
            0 <= i < len(atoms)
            and 0 <= j < len(atoms)
            and i != j
            and j not in adjacent[i]
            and w in (1, 2),
            "bond",
        )
        adjacent[i][j] = adjacent[j][i] = w
    xyz = {}
    ns = []
    ring = set()
    for i, (z, q, h, *position) in enumerate(atoms):
        pt = normalized(position, frame)
        if z == 1:
            require(
                q == h == 0
                and len(adjacent[i]) == 1
                and sum(adjacent[i].values()) == 1
                and atoms[next(iter(adjacent[i]))][0] != 1,
                "hydrogen",
            )
            continue
        require(h == 0 if explicit else h >= 0, "implicit")
        xyz[i] = pt
        if z == 7:
            require(q in (0, 1) and h + sum(adjacent[i].values()) == 3 + q, "nitrogen")
            ns.append(i)
        else:
            require(z == 6 and not q and h + sum(adjacent[i].values()) == 4, "carbon")
            ring.add(i)
    require(len(ns) == 2 and len(ring) == 7 and sum(atoms[i][1] for i in ns) == charge, "formula")
    heavy = {i: {j: w for j, w in adjacent[i].items() if j in xyz} for i in xyz}
    require(all(len(heavy[n]) == 1 for n in ns), "terminal nitrogen")
    (hub,) = set(next(iter(heavy[n])) for n in ns)
    ring.remove(hub)
    ns.sort(key=lambda i: -heavy[i][hub])
    require(
        [heavy[n][hub] for n in ns] == [2, 1] and [atoms[n][1] for n in ns] == [charge, 0],
        "amidine",
    )
    (first,) = set(heavy[hub]) - set(ns)
    require(heavy[hub][first] == 1 and first in ring, "attachment")
    for i in ring:
        require(sorted(w for j, w in heavy[i].items() if j in ring) == [1, 2], "ring bonds")
    # Every assignment must place the substituted carbon first. Its two
    # ring neighbours exhaust the possible traversal directions.
    assignments = []
    for second in sorted(set(heavy[first]) & ring):
        order = [first, second]
        while len(order) < 6:
            (nxt,) = (set(heavy[order[-1]]) & ring) - set(order)
            order.append(nxt)
        require(set(order) == ring and first in heavy[order[-1]], "cycle")
        assignments.append([xyz[i] for i in order + [hub] + ns])
    require(len(assignments) == 2, "ring symmetry")
    return assignments


def compare(native, assignments, charge):
    def error(pose):
        return math.sqrt(
            math.fsum(math.dist(a, b) ** 2 for a, b in zip(native, pose, strict=True)) / 9
        )

    strict = min(map(error, assignments))
    swapped = min(error(row[:-2] + row[-2:][::-1]) for row in assignments)
    return strict, min(strict, swapped) if charge else strict


def observe(path, args, native, archive):
    build, extraction, frame, charge, score, steps, mode, rep = args
    lines = path.read_text().splitlines()
    data = list(map(json.loads, lines))
    if data[-1][0] == "error":
        return {"error": data[-1][1:]}
    head, receptor, retained, *poses, done = data
    require(
        head[:4] == ["input", charge, score, steps]
        and done == ["done", len(poses)]
        and 1 <= len(poses) <= 4,
        "record",
    )
    require(retained == ["retained", True, *head[4:]], "inputs modified")
    ref, query = head[4:]
    require(native in ligand(ref, charge, frame, False), "reference")
    ligand(query, charge, frame, False)
    require(receptor[0] == "protein", "protein tag")
    atoms, bonds = receptor[1]
    observed = Counter()
    for z, q, h, *xyz in atoms:
        pt = normalized(xyz, frame)
        require(h == 0, "implicit receptor H")
        if z != 1:
            observed[z, pt] += 1
    protein, water, calcium = archive
    require(set(observed) <= set(calcium) | set(protein) | set(water), "unknown atoms")
    require(
        all(observed[k] == 1 for k in observed if k in water or k in calcium), "duplicate solvent"
    )
    if build != "pin":
        require(observed - (calcium + water) == protein, "protein heavy atoms")
    else:
        require(
            all(k[0] == 8 and k in protein and v == 2 for k, v in observed.items() if v > 1),
            "unexpected duplicate",
        )
        require(
            sum((protein - observed).values()) == 1
            and sum((observed - protein - calcium - water).values()) == 9,
            "pinned oxygen issue",
        )
    require((observed & calcium) == calcium, "calcium")
    waters = sum((observed & water).values())
    require(not waters or extraction == "default", "waters")
    stats = dict(
        atoms=len(atoms),
        bonds=len(bonds),
        charge=sum(a[1] for a in atoms),
        waters=waters,
        missing=sum((protein - observed).values()),
        extra=sum((observed - protein - calcium - water).values()),
        digest=hashlib.sha256(lines[1].encode()).hexdigest(),
    )
    records = []
    last = -math.inf
    for tag, value, terms, graph in poses:
        require(tag == "pose" and math.isfinite(value) and value >= last, "ranking")
        require(
            (
                terms is None
                if score == "IDOSCORE"
                else terms
                and set(terms) == {"HBOND", "PLP", "METAL", "STRAIN"}
                and all(map(math.isfinite, terms.values()))
            ),
            "terms",
        )
        last = value
        strict, interchangeable = compare(native, ligand(graph, charge, frame, True), charge)
        records.append([value, strict, interchangeable])
    return dict(receptor=stats, poses=records)


def inputs(root):
    raw, coords = source(root / "3PTB.pdb", root / "3PTB.cif")
    groups = Counter(), Counter(), Counter()
    for kind, serial, name, res, chain, index, z, het, *xyz in raw:
        if kind == "cif" and res != "BEN":
            group = 0 if not het else 1 if res == "HOH" else 2
            groups[group][z, tuple(xyz)] += 1
    require([sum(x.values()) for x in groups] == [1629, 62, 1], "source groups")
    return list(map(tuple, coords)), groups


def summarize(poses):
    return dict(
        searches=len(poses),
        returned=sum(map(len, poses)),
        strict=sum(p[0][1] <= 2 for p in poses),
        first=sum(p[0][2] <= 2 for p in poses),
        anyRank=sum(min(x[2] for x in p) <= 2 for p in poses),
        closerLater=sum(min(x[2] for x in p) < p[0][2] for p in poses),
        improvedFirst=sum(p[0][2] < p[0][1] for p in poses),
        median=median(p[0][2] for p in poses),
        medianStrict=median(p[0][1] for p in poses),
        worstFirst=max(p[0][2] for p in poses),
    )


def contrast(first):
    """Hold the other five inputs fixed. Each configuration contributes once."""
    axes = [
        ("peptides", 0, "parent", "ordered"),
        ("peptidesWithOtherChanges", 0, "combined", "union"),
        ("extraction", 1, "default", "detached"),
        ("frame", 2, "cif", "pdb"),
        ("charge", 3, "0", "1"),
        ("steps", 5, "0", "12"),
    ]
    rows = {}
    for name, col, left, right in axes:
        diffs = []
        for key, poses in first.items():
            parts = key.split("-")
            if parts[col] != left:
                continue
            parts[col] = right
            other = first.get("-".join(parts))
            if other:
                diffs.append(other[0][2] - poses[0][2])
        if diffs:
            # Positive differences mean the first ranked pose moved further from BEN.
            rows[name] = dict(
                pairs=len(diffs),
                closer=sum(x < -1e-12 for x in diffs),
                farther=sum(x > 1e-12 for x in diffs),
                equivalent=sum(abs(x) <= 1e-12 for x in diffs),
                median=median(diffs),
                maxAbsolute=max(map(abs, diffs)),
            )
    return rows


def analyze(root, folder):
    path = folder / "captures.json"
    binding = digest(path)
    record = json.loads(path.read_text())
    code = Path(__file__).resolve()
    for src in [
        code.with_name("redock_capture.py"),
        code.parents[1] / "validation/ensembles/Redock.java",
        Path("scripts/crystal_pose.py"),
        Path("scripts/ccd_sketch.py"),
    ]:
        require(digest(src) == record["inputs"][src.name], "sources")
    native, archive = inputs(root)
    frames = defaultdict(list)
    stable = {}
    errors = {}
    receptors = {}
    first = {}
    raw = record["records"]
    require(set(raw) == {label(a) for a in conditions()}, "condition set")
    for key in conditions():
        name = label(key)
        build, extraction, frame, charge, score, steps, mode, rep = key
        group = label(key[:-2])
        file = folder / (name + ".jsonl")
        require(digest(file) == raw[name], "digest")
        cases = frames[group]
        obs = observe(file, key, native, archive)
        if "error" in obs:
            errors[name] = obs["error"]
        else:
            receptor = obs["receptor"]
            rid = label(key[:3])
            require(receptors.setdefault(rid, receptor) == receptor, "preparation " + name)
            if not cases:
                first[group] = obs["poses"]
        cases.append(raw[name])
    for group, hashes in frames.items():
        stable[group] = len(set(hashes))
    groups = defaultdict(list)
    for name, poses in first.items():
        build, extraction, frame, charge, score, steps = name.split("-")
        groups[label((build, extraction, score))].append(poses)
    return dict(
        inputs=record["inputs"],
        builds=record["builds"],
        capture=binding,
        analysis=digest(code),
        traces={k: v[0] for k, v in frames.items()},
        variants={k: v for k, v in stable.items() if v != 1},
        errors=errors,
        receptors=receptors,
        results={k: summarize(v) for k, v in groups.items()},
        poses=first,
        differences=contrast(first),
    )


if __name__ == "__main__":
    report = analyze(*map(Path, sys.argv[1:]))
    print(json.dumps(report, indent=2, sort_keys=True))
    require(not report["errors"] and not report["variants"], "search failures or non-repeatability")
