"""Independently assign all returned BEN poses in the coordinate frame returned by each parser."""

from functools import lru_cache
from itertools import permutations
import json
import math
from pathlib import Path
import sys

from common import require, sha

# Keyed by the archive atom names. Only adjacency is needed within the phenyl ring.
EDGES = [(i, (i + 1) % 6) for i in range(6)] + [(0, 6), (6, 7), (6, 8)]


def target(file):
    positions = {}
    for row in file.read_text().splitlines():
        if not row.startswith("HETATM"):
            continue
        tokens = row.split()
        if tokens[5 if file.suffix == ".cif" else 3] != "BEN":
            continue
        if file.suffix == ".cif":
            key = tokens[3]
            point = tokens[10:13]
        else:
            key = tokens[2]
            point = tokens[6:9]
        require(key not in positions and len(point) == 3, "BEN record")
        x, y, z = map(float, point)
        positions[key] = (x, -y, -z) if file.suffix == ".pdb" else (x, y, z)
    require(len(positions) == 9, "BEN atom count")
    return [positions[k] for k in "C1 C2 C3 C4 C5 C6 C N1 N2".split()]


@lru_cache(maxsize=64)
def assign(elements, bonds, q):
    carbons = [i for i, z in enumerate(elements) if z == 6]
    nitrogens = [i for i, z in enumerate(elements) if z == 7]
    require((len(carbons), len(nitrogens)) == (7, 2), "elements")
    links = {}
    for i, j, b in bonds:
        if 1 in (elements[i], elements[j]):
            continue
        require(i != j and (i, j) not in links, "duplicate")
        links[i, j] = links[j, i] = b
    require(len(links) == 18, "edge count")
    allowed = []
    for skeleton in permutations(carbons):
        for ends in permutations(nitrogens):
            key = skeleton + ends
            if all((key[i], key[j]) in links for i, j in EDGES):
                strict = links[key[6], key[7]] == 2
                if strict or q == 1:
                    allowed.append((key, strict))
    require(len(allowed) == 2 + 2 * q and sum(int(s) for _, s in allowed) == 2, "assignments")
    return allowed


def exhaustive(native, graph, q):
    atoms, bonds = graph
    scores = []
    for key, strict in assign(tuple(a[0] for a in atoms), tuple(map(tuple, bonds)), q):
        total = 0.0
        for i, j in enumerate(key):
            for d in range(3):
                total += (atoms[j][3 + d] - native[i][d]) ** 2
        scores.append((math.sqrt(total) / 3, strict))
    return min(s for s, c in scores if c), min(s for s, c in scores)


def audit(archive, folder, report):
    targets = {e: target(archive / f"3PTB.{e}") for e in ("pdb", "cif")}
    observed = json.loads(report.read_text())
    captures = json.loads((folder / "captures.json").read_text())["records"]
    total = 0
    max_error = 0
    for key, digest in captures.items():
        file = folder / (key + ".jsonl")
        require(sha(file) == digest, "different input")
        build, extraction, frame, q, method, steps, mode, rep = key.split("-")
        saved = observed["poses"][key.rsplit("-", 2)[0]]
        results = [
            json.loads(row) for row in file.read_text().splitlines() if row.startswith('["pose",')
        ]
        for pose, (score, strict, symmetry) in zip(results, saved, strict=True):
            require(pose[1] == score, "score")
            a, b = exhaustive(targets[frame], pose[3], int(q))
            require(abs(a - strict) < 1e-12 and abs(b - symmetry) < 1e-12, "assignment")
            max_error = max(max_error, abs(a - strict), abs(b - symmetry))
            total += 1
    return dict(
        checker=sha(__file__), report=sha(report), observations=total, maxDifference=max_error
    )


if __name__ == "__main__":
    print(json.dumps(audit(*map(Path, sys.argv[1:])), indent=2))
