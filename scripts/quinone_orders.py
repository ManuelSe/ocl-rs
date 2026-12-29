"""Compare mapped C=O recovery on the development CCD projection."""

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sites(row):
    atoms = row["atoms"]
    graph = [dict() for _ in atoms]
    for a, b, order in row["bonds"]:
        graph[a][b] = graph[b][a] = order
    pairs = {}
    for a, atom in enumerate(atoms):
        if atom[0] == 8 and len(graph[a]) == 1:
            b, order = next(iter(graph[a].items()))
            if atoms[b][0] == 6 and order == 2:
                pairs[b] = a
    if len(pairs) < 2:
        return []

    def rings(path):
        if len(path) == 6:
            if path[0] not in graph[path[-1]]:
                return
            if sum(graph[path[i]][path[i-1]] == 2 for i in range(6)) != 2:
                return
            for i in (1, 3, 5):
                if path[i] in pairs:
                    yield path[i]
            return
        for b in graph[path[-1]]:
            if b not in path and atoms[b][0] == 6:
                yield from rings(path + [b])

    chosen = sorted({b for a in pairs for b in rings([a])})
    return [[b, pairs[b]] for b in chosen]


def prepare(source, folder):
    manifest = json.loads((ROOT / "reports/ccd.json").read_text())
    require(digest(source) == manifest["inputs"]["reference.jsonl"], "wrong CCD data")
    expected, missing = [], {}
    with source.open() as rows, (folder / "inputs.jsonl").open("w") as out:
        for row in map(json.loads, rows):
            pairs = sites(row)
            if not pairs:
                continue
            key, atoms = row["id"], row["atoms"]
            require(len(pairs) == 2, "ambiguous selection")
            if any(a[2] is None for a in atoms):
                missing[key] = "charge"
                continue
            if any(None in a[3:] for a in atoms):
                missing[key] = "coordinates"
                continue
            require(all(a[1] == 0 for a in atoms), "unexpected isotope")
            edges = [[a, b] for a, b, _ in row["bonds"] if atoms[a][0] != 1 and atoms[b][0] != 1]
            if key == "4QS":
                require([9, 13] not in edges and atoms[9][0] == atoms[13][0] == 8, "oxygen pair")
                require(round(math.dist(atoms[9][3:], atoms[13][3:]), 3) == 1.588, "distance")
            out.write(json.dumps(dict(id=key, atoms=atoms, edges=edges, sites=pairs)) + "\n")
            expected.append(key)
    require(missing == {"0K8": "charge", "814": "coordinates"}, "unexpected exclusions")
    require(len(set(expected)) == len(expected) == 95, "input count")
    return expected


def assess(lines, keys):
    rows = iter(lines)
    counts = Counter()
    for name in keys:
        for trial in range(32):
            for mode in range(3):
                row = next(rows, "").split()
                require(len(row) == 5 and row[:3] == [name, str(trial), str(mode)], "order")
                # Keep the one topology mismatch distinct from the independent expectation.
                if row[3:] != ["=", "22"]:
                    require(name == "4QS" and mode == 2 and row[3:] == ["+9:13", "11"], row)
                    counts["inferredConnectivityMismatch"] += 1
                else:
                    counts["inferredMatch" if mode == 2 else "suppliedMatch"] += 1
    require(next(rows, None) is None, "trailing capture")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "output", "gson", "jar"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    folder = args.output
    classes = folder / "classes"
    classes.mkdir(parents=True)
    keys = prepare(args.reference, folder)
    probe = ROOT / "validation/differential/QuinoneOrders.java"
    deps = os.pathsep.join(map(str, [args.gson, args.jar]))
    subprocess.run(["javac", "-proc:none", "-cp", deps, "-d", classes, probe], check=True)
    output = folder / "observations.txt"
    with output.open("w") as stream:
        subprocess.run(["java", "-ea", "-Xmx256m", "-cp", str(classes) + os.pathsep + deps,
                        "QuinoneOrders", folder / "inputs.jsonl"], stdout=stream, check=True)
    lines = output.read_text().splitlines()
    counts = assess(lines, keys)
    require(counts["inferredConnectivityMismatch"] == 32, "4QS needs review")
    for bad in [lines[1:], lines + lines[:1], [lines[0][:-2] + "11"] + lines[1:],
                [row.replace("+9:13", "+8:13") for row in lines]]:
        try:
            assess(bad, keys)
        except ValueError:
            continue
        raise AssertionError("damage missed")
    summary = dict(counts=counts, jar=digest(args.jar), input=digest(folder / "inputs.jsonl"),
                   output=digest(output), probe=digest(probe))
    (folder / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(counts)


if __name__ == "__main__":
    main()
