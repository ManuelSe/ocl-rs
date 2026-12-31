"""Check peptide bonds against the deposited chain sequence in both coordinate frames."""

from collections import Counter
from itertools import permutations, product
import json
import math
from pathlib import Path

from crystal_pose import source, digest, require


def reference(pdb, cif):
    source(pdb, cif)
    residues = {}
    for line in pdb.read_text().splitlines():
        if line.startswith("ATOM  "):
            key = (line[21], int(line[22:26]), line[26].strip())
            name = line[12:16].strip()
            group = residues.setdefault(key, dict(res=line[17:20]))
            require(name not in group, "duplicate site")
            group[name] = tuple(float(line[j : j + 8]) for j in (30, 38, 46))
    labels = {}
    for line in cif.read_text().splitlines():
        if line.startswith("ATOM "):
            fields = line.split()
            if fields[3] == "CA":
                key = (fields[18], int(fields[16]), fields[9].replace("?", ""))
                labels[key] = int(fields[8])
    require(len(residues) == 223 and list(residues) == sorted(labels, key=labels.get), "sequence")
    keys = list(residues)
    require([labels[k] for k in keys] == list(range(1, 224)), "labels")
    cysteines = set()
    links = set()
    for a, b in zip(keys, keys[1:]):
        edge = (residues[a]["C"], residues[b]["N"])
        require(0 < math.dist(*edge) < 1.8, "source contact")
        links.add(edge)
        if residues[a]["res"] == "CYS":
            cysteines.add(edge)
    ordered = sorted(keys)
    alphabetical = {(residues[a]["C"], residues[b]["N"]) for a, b in zip(ordered, ordered[1:])}
    require(
        len(links) == 222 and len(cysteines) == 12 and len(links - alphabetical) == 9, "contacts"
    )
    return links, cysteines, links - alphabetical


def read(file):
    rows = {}
    pairs = {}
    for line in file.read_text().splitlines():
        kind, *t = line.split()
        if kind == "pair":
            n, mode, i, j, k, found = t
            key = int(n), int(mode), i.replace("_", ""), j.replace("_", ""), int(k)
            require(key not in pairs and found in ("true", "false"), "probe")
            pairs[key] = found == "true"
        elif kind == "assembly":
            s, m, *w = t
            key = s, int(m)
            require(key not in rows, "repeat")
            atoms = []
            edges = Counter()
            rows[key] = atoms, edges, w
        elif kind == "atom":
            n, z, *coords = t
            x, y, zpos = map(float, coords)
            atoms.append(
                (int(n), int(z), x, y if s == "cif" else -y, zpos if s == "cif" else -zpos)
            )
        else:
            require(kind == "bond", "type")
            i, j, k = map(int, t)
            edges[(*sorted([atoms[i], atoms[j]]), k)] += 1
    require(set(rows) == set(product(("cif", "pdb"), range(5))), "modes")
    return pairs, rows


def run(pdb, cif, directory):
    links, cysteines, shifted = reference(pdb, cif)
    outputs = {}
    cases = {
        (n, m, i, j, k): k == 0
        for n, m in product((-2, 0, 7, 9999), range(3))
        for i, j in permutations(("", "A", "B", "Z"), 2)
        for k in range(2 if m else 3)
    }
    samples = {}
    for name in ("pin", "pinfix", "current26", "master", "pdb-021", "union73", "union74"):
        paths = [directory / f"{name}-{flag}.txt" for flag in ("ea", "da")]
        require(digest(paths[0]) == digest(paths[1]), "assertion modes")
        pairs, rows = read(paths[0])
        ordered = name in {"pinfix", "pdb-021", "union74"}
        require(set(pairs) == set(cases), "synthetic panel")
        failures = {k for k, v in pairs.items() if cases[k] != v}
        require(
            failures == {k for k in cases if not ordered and k[2] > k[3] and k[4] == 0},
            "insertion cases",
        )
        expected = set() if ordered else shifted.copy()
        if name in ("pin", "pinfix"):
            expected |= cysteines
        for key, (atoms, edges, w) in rows.items():
            contacts = {
                (c[2:], n[2:])
                for i, j, k in edges
                for c, n in ((i, j), (j, i))
                if k == 1 and c[1] == 6 and n[1] == 7
            }
            require(links - contacts == expected, "missing peptide bonds " + name + " " + str(key))
        samples[name] = rows
        outputs[name] = dict(trace=digest(paths[0]), missing=len(expected), failed=len(failures))
    for left, right in [("current26", "pdb-021"), ("union73", "union74")]:
        for key, (atoms, edges, w) in samples[left].items():
            a, b, v = samples[right][key]
            require(w == v and Counter(atoms) == Counter(a) and not edges - b, "preserved input")
            extra = b - edges
            require(sum(extra.values()) == len(shifted), "additions")
    return dict(
        distances=[f(math.dist(*pair) for pair in links) for f in (min, max)],
        source=[digest(pdb), digest(cif)],
        checker=digest(Path(__file__)),
        outputs=outputs,
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=2, sort_keys=True))
