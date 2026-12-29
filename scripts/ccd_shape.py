"""Replay shape round trips exclusively on the checksummed CCD development files."""

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import zipfile

from common import read, require, run, sha, write

SOURCE = Path("validation/differential/CcdShape.java")
ELEMENTS = {6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "CL", 35: "BR"}
MODES = ("direct", "conf", "canonical", "Hswap", "two")
METRICS = (
    "hydrogen",
    "heavy",
    "distance",
    "feature",
    "direction",
    "relativeFeature",
    "binRatio",
)


def eligible(row):
    atoms = row["atoms"]
    counts = Counter(a[0] for a in atoms)
    if not (counts[1] and counts[6] and 4 <= len(atoms) - counts[1] <= 22):
        return False
    if any(
        (z != 1 and z not in ELEMENTS)
        or mass != 0
        or charge != 0
        or not all(v is not None and math.isfinite(v) for v in xyz)
        for z, mass, charge, *xyz in atoms
    ):
        return False
    if (
        len(set(tuple(a[3:]) for a in atoms)) != len(atoms)
        or len(set(a[5] for a in atoms)) == 1
    ):
        return False
    links = [[] for a in atoms]
    for i, j, b in row["bonds"]:
        if b not in (1, 2, 3):
            return False
        links[i].append(j)
        links[j].append(i)
    visited = {0}
    q = [0]
    while q:
        for j in links[q.pop()]:
            if j not in visited:
                visited.add(j)
                q.append(j)
    if len(visited) != len(atoms):
        return False
    # Independent check of scripts/ccd.py partition(), using heavy element symbols.
    # Sort by symbol rather than formula text (C and CL share a prefix).
    names = {ELEMENTS[n]: c for n, c in counts.items() if n != 1}
    key = ",".join(f"{s}{names[s]}" for s in sorted(names))
    digest = hashlib.sha256(("ocl-rs-ccd-v1/" + key).encode()).digest()
    require(int.from_bytes(digest, "big") % 5 != 0, "outside the development partition")
    return True


def select(folder, path):
    digests = read("reports/ccd.json")["inputs"]
    refs, requests = folder / "reference.jsonl", folder / "requests.jsonl"
    for f in (refs, requests):
        require(sha(f) == digests[f.name], "wrong development input")
    with refs.open() as stream:
        keys = [r["id"] for r in map(json.loads, stream) if eligible(r)]
    chosen = set(
        sorted(
            keys, key=lambda k: hashlib.sha256(("ocl-shape-009/" + k).encode()).digest()
        )[:512]
    )
    ids = []
    with path.open("w") as out, requests.open() as stream:
        for row in map(json.loads, stream):
            key = row["id"]
            if key in chosen:
                ids.append(key)
                out.write(key + "\n" + row["mol"].split("M  END")[0] + "M  END\n$$$$\n")
    require(
        len(ids) == len(set(ids)) == 512 and set(ids) == chosen, "sample membership"
    )
    return ids, dict(
        eligible=len(keys),
        selected=len(ids),
        developmentChecks=len(keys),
        projections={f.name: digests[f.name] for f in (refs, requests)},
        sample=sha(path),
    )


def capture(classes, libs, sample, target, ids):
    cp = os.pathsep.join(map(str, [classes, *libs]))
    with target.open("w") as out:
        run("java", "-ea", "-Xmx1g", "-cp", cp, "CcdShape", str(sample), stdout=out)
    data = {}
    for line in target.read_text().splitlines():
        key, mode, flags, *values, wire = line.split()
        require(len(values) == 12 and len(wire) == 64, "unexpected observation")
        x = list(map(float, values))
        require(all(map(math.isfinite, x)), "nonfinite measurement")
        require((key, mode) not in data, "duplicate observation")
        data[key, mode] = (set(flags.split(",")) - {"ok"}, x, wire)
    require(
        list(data) == [(k, m) for k in ids for m in MODES], "order or coverage mismatch"
    )
    return data


def summarize(before, after, ids, mode):
    pairs = [(before[k, mode], after[k, mode]) for k in ids]
    diagnostics = {"h", "heavy", "atomPos", "geom", "ppPos"}

    def counts(idx):
        return dict(Counter(flag for pair in pairs for flag in pair[idx][0]))

    added = sum(bool(b[0] - a[0]) for a, b in pairs)
    require(not added, "previously passing check regressed in " + mode)
    require(
        not (set(counts(1)) - diagnostics), "candidate mapping or precision failure"
    )
    unchanged = sum(a[2] == b[2] for a, b in pairs)
    if mode == "canonical":
        require(unchanged == len(ids), "canonical wire changed")
    return dict(
        before=counts(0),
        after=counts(1),
        newFailures=added,
        unchangedRecords=unchanged,
        tested=dict(
            zip(
                ("tetrahedra", "donors", "features", "hydrogens", "stereoCenters"),
                [int(sum(b[1][j] for a, b in pairs)) for j in (0, 1, 2, 3, 9)],
            )
        ),
        maxima=dict(
            zip(
                METRICS,
                [
                    round(max(b[1][j] for a, b in pairs), 7)
                    for j in (4, 5, 6, 7, 8, 10, 11)
                ],
            )
        ),
    )


def fingerprint(library):
    result = {}
    for name in ("DescriptorHandlerShape", "MolecularVolume"):
        path = "com/actelion/research/chem/phesa/" + name + ".class"
        if library.is_dir():
            data = (library / path).read_bytes()
        else:
            with zipfile.ZipFile(library) as archive:
                data = archive.read(path)
        result[name] = hashlib.sha256(data).hexdigest()
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("development", type=Path)
    p.add_argument("parent", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    sample = out / "sample.sdf"
    ids, inputs = select(args.development, sample)
    classes = out / "classes"
    classes.mkdir()
    run("javac", "-proc:none", "-cp", str(args.parent), "-d", str(classes), str(SOURCE))
    results = {}
    for name, libs in [
        ("before", [args.parent]),
        ("after", [args.candidate, args.parent]),
    ]:
        results[name] = capture(classes, libs, sample, out / name, ids)
    write(
        out / "summary.json",
        dict(
            inputs=inputs,
            sources={str(SOURCE): sha(SOURCE), "scripts/ccd_shape.py": sha(__file__)},
            parent=fingerprint(args.parent),
            candidate=fingerprint(args.candidate),
            captures={k: sha(out / k) for k in results},
            panels={
                m: summarize(results["before"], results["after"], ids, m) for m in MODES
            },
        ),
    )


if __name__ == "__main__":
    main()
