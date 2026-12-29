"""Generate paired mapped reaction records strictly from CCD development coordinates."""

import argparse
from collections import Counter
import itertools
import json
import os
from pathlib import Path
import subprocess

from ccd_sketch import digest, require

ROOT = Path(__file__).resolve().parents[1]
PAIRS = [
    ("ALA", "DAL"),
    ("SER", "DSN"),
    ("VAL", "DVA"),
    ("LEU", "DLE"),
    ("PRO", "DPR"),
    ("ILE", "DIL"),
]
# Zero-based indices in the paired CCD rows, ordered by chemical role:
# N, alpha C, carboxyl C, carbonyl O, hydroxyl O, then the side chain starting at beta C.
ORDER = {
    "ALA": [0, 1, 2, 3, 5, 4],
    "DAL": [0, 1, 3, 4, 5, 2],
    "SER": [0, 1, 2, 3, 6, 4, 5],
    "DSN": [0, 1, 2, 3, 4, 5, 6],
    "VAL": [0, 1, 2, 3, 7, 4, 5, 6],
    "DVA": [0, 1, 5, 6, 7, 2, 3, 4],
    "LEU": [0, 1, 2, 3, 8, 4, 5, 6, 7],
    "DLE": [0, 1, 6, 7, 8, 2, 3, 4, 5],
    "PRO": [0, 1, 2, 3, 7, 4, 5, 6],
    "DPR": [0, 1, 5, 6, 7, 2, 3, 4],
    "ILE": [0, 1, 2, 3, 8, 4, 5, 6, 7],
    "DIL": [0, 1, 2, 3, 8, 4, 5, 6, 7],
    "GLY": [0, 1, 2, 3, 4],
}
LABELS = [7, 999, 31, 11, 13, 67, 71, 73, 79]
PRIORITY = {999: [7, 31, 67], 67: [999, 71, 73]}


def load(folder):
    pin = json.loads((ROOT / "reports/ccd.json").read_text())
    result = {}
    for name in ["reference.jsonl", "requests.jsonl"]:
        file = folder / name
        require(digest(file) == pin["inputs"][name], "wrong CCD input")
        with file.open() as stream:
            for row in map(json.loads, stream):
                key = row["id"]
                if key not in ORDER:
                    continue
                if name == "reference.jsonl":
                    result[key] = row
                else:
                    lines = row["mol"].splitlines()
                    ref = result[key]
                    require(
                        int(lines[3][12:15]) == (key != "GLY"), key + " chiral flag"
                    )
                    require(int(lines[3][:3]) == len(ref["atoms"]), key + " atom count")
                    for n, atom in enumerate(ref["atoms"]):
                        require(
                            atom[1] == atom[2] == 0
                            and atom[3:]
                            == [float(lines[4 + n][k : k + 10]) for k in (0, 10, 20)],
                            key + " input",
                        )
                    ref["checked"] = True
    require(
        result.keys() == ORDER.keys() and all(i["checked"] for i in result.values()),
        "incomplete panel",
    )
    return result


def label(key, index):
    if index not in ORDER[key]:
        return 0
    ordinal = ORDER[key].index(index)
    return 101 + ordinal if key == "GLY" else LABELS[ordinal]


def handed(points):
    a, b, c = ([x - y for x, y in zip(p, points[3], strict=True)] for p in points[:3])
    det = sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )
    require(abs(det) > 1, "indeterminate tetrahedron")
    return 2 if det > 0 else 1


def placement(row, transform):
    xyz = []
    for _, _, _, x, y, z in row["atoms"]:
        xyz.append([(x, y, z), (3 - y, x - 4, z + 2), (-x, y, z)][transform])
    return xyz


def expected(row, transform):
    key = row["id"]
    xyz = placement(row, transform)
    bonds = [[] for a in row["atoms"]]
    for i, j, k in row["bonds"]:
        bonds[i].append((j, k))
        bonds[j].append((i, k))
    result = {}
    for i in ORDER[key]:
        tag = label(key, i)
        z = row["atoms"][i][0]
        edges = sorted([label(key, j), k] for j, k in bonds[i] if label(key, j))
        hydrogen = [j for j, k in bonds[i] if not label(key, j)]
        require(all(row["atoms"][j][0] == 1 for j in hydrogen), key + " hydrogen")
        require(sum(k for _, k in bonds[i]) == {6: 4, 7: 3, 8: 2}[z], key + " valence")
        cip = 0
        if tag == 999 or (tag == 67 and key in ("ILE", "DIL")):
            indices = [ORDER[key][LABELS.index(k)] for k in PRIORITY[tag]] + hydrogen
            require(
                len(indices) == 4 and set(indices) == {j for j, k in bonds[i]},
                key + " tetrahedron",
            )
            cip = handed([xyz[j] for j in indices])
        result[str(tag)] = [z, len(hydrogen), edges, cip]
    return result


def block(row, version, transform, reverse):
    key = row["id"]
    xyz = placement(row, transform)
    atoms = row["atoms"]
    bonds = row["bonds"]
    order = list(range(len(atoms)))
    if reverse:
        order.reverse()
        bonds = list(reversed(bonds))
    indices = {i: n + 1 for n, i in enumerate(order)}
    symbols = {1: "H", 6: "C", 7: "N", 8: "O"}
    if version == 2:
        out = [
            "$MOL",
            key,
            "  OCL-RS  12292600003D",
            "",
            f"{len(atoms):3}{len(bonds):3}  0  0{int(key!='GLY'):3}  0  0  0  0  0999 V2000",
        ]
        for i in order:
            x, y, z = xyz[i]
            line = (
                f"{x:10.4f}{y:10.4f}{z:10.4f} {symbols[atoms[i][0]]:<3} 0" + "  0" * 8
            )
            require(len(line) == 60, "map field")
            out.append(line + f"{label(key,i):3}  0  0")
        out.extend(
            f"{indices[i]:3}{indices[j]:3}{k:3}  0  0  0  0" for i, j, k in bonds
        )
        return out + ["M  END"]
    out = [
        "BEGIN CTAB",
        f"COUNTS {len(atoms)} {len(bonds)} 0 0 {int(key!='GLY')}",
        "BEGIN ATOM",
    ]
    for i in order:
        x, y, z = xyz[i]
        out.append(
            f"{indices[i]} {symbols[atoms[i][0]]} {x:.4f} {y:.4f} {z:.4f} {label(key,i)}"
        )
    out.extend(["END ATOM", "BEGIN BOND"])
    out.extend(
        f"{n+1} {k} {indices[i]} {indices[j]}" for n, (i, j, k) in enumerate(bonds)
    )
    out.append("END BOND")
    centers = [
        str(indices[i])
        for i in order
        if label(key, i) == 999 or (label(key, i) == 67 and key in ("ILE", "DIL"))
    ]
    if centers:
        out.extend(
            [
                "BEGIN COLLECTION",
                f"MDLV30/STEABS ATOMS=({len(centers)} {' '.join(centers)})",
                "END COLLECTION",
            ]
        )
    return ["M  V30 " + s for s in out + ["END CTAB"]]


def records(data):
    for (left, right), v, t, flip, retain, swap in itertools.product(
        PAIRS, (2, 3), range(3), range(2), range(2), range(2)
    ):
        if flip:
            left, right = right, left
        if retain:
            right = left
        out = [
            "$RXN" if v == 2 else "$RXN V3000",
            "paired CCD",
            "  synthetic",
            "no shortcut",
            "  2  2" if v == 2 else "M  V30 COUNTS 2 2",
        ]
        for k, (key, side) in enumerate([(left, "REACTANT"), (right, "PRODUCT")]):
            if v == 3:
                out.append("M  V30 BEGIN " + side)
            reverse = bool(k ^ swap)
            for part in ["GLY", key] if reverse else [key, "GLY"]:
                out.extend(block(data[part], v, t, reverse))
            if v == 3:
                out.append("M  V30 END " + side)
        if v == 3:
            out.append("M  END")
        yield dict(id=f"{left}-{right}-{v}-{t}-{swap}", rxn="\n".join(out) + "\n")


PATHS = [
    "source",
    "table2",
    "table3",
    "embedded2",
    "embedded3",
    "code2",
    "code3",
    "after",
]


def check(data, key, path, value):
    require(isinstance(value, list) and len(value) == 2, "reaction sides")
    left, right, _, t, _ = key.split("-")
    for part, side in zip((left, right), value, strict=True):
        require(len(side) == 2, "participant count")
        roles = {part, "GLY"}
        for mol in side:
            tags = {a["map"]: a for a in mol}
            name = part if 999 in tags else "GLY"
            require(name in roles, "participant identity")
            roles.remove(name)
            want = expected(data[name], int(t))
            require(
                len(tags) == len(mol) and set(tags) == set(map(int, want)), "labels"
            )
            for labelno, a in tags.items():
                z, nh, edges, hand = want[str(labelno)]
                require(a["element"] == z and a["mass"] == a["charge"] == 0, "atom")
                require(sorted(a["edges"]) == edges, "neighbors")
                require(a["implicit"] + a["explicit"] == nh, "hydrogen")
                require(a["cip"] == hand and a["group"] == 0, "stereochemistry")
                if path.startswith("embedded"):
                    require(a["explicit"] == 0 and a["xyz"][2] == 0, "2D layout")
                else:
                    require(a["implicit"] == 0, "explicit hydrogen")
                    if hand:
                        p = [tags[k]["xyz"] for k in PRIORITY[labelno]] + [a["xyz"]]
                        require(handed(p) == hand, "signed volume")
        require(not roles, "missing participant")


def controls(data, first):
    import copy

    key = first["id"]
    check(data, key, "source", first["source"])
    # Mutate only the product drawing. Select by sparse map, never record order.
    for field, value in (
        ("map", 7),
        ("cip", 2),
        ("charge", 1),
        ("explicit", 0),
        ("edges", []),
        ("group", 1),
        ("xyz", [0, 0, 0]),
    ):
        x = copy.deepcopy(first["source"])
        atom = next(a for m in x[1] for a in m if a["map"] == 999)
        if field == "xyz":
            for mol in x[1]:
                for a in mol:
                    a["xyz"][2] *= -1
        else:
            atom[field] = value
        try:
            check(data, key, "source", x)
        except ValueError:
            continue
        raise ValueError("undetected change to " + field)


def audit(data, ids, observations, target):
    counts = Counter()
    require([row["id"] for row in observations] == ids, "record order")
    controls(data, observations[0])
    with target.open("w") as out:
        for row in observations:
            key = row["id"]
            result = {"id": key}
            for path in PATHS:
                item = row.get(path, row.get("error", "missing"))
                if isinstance(item, str):
                    status = item
                else:
                    try:
                        check(data, key, path, item)
                        if path == "after":
                            require(item == row["source"], "mutation")
                        status = "match"
                    except ValueError as e:
                        status = "difference/" + str(e)
                counts[path + "/" + status] += 1
                result[path] = status
            out.write(json.dumps(result, sort_keys=True) + "\n")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("development", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("gson", type=Path)
    parser.add_argument("pin", type=Path)
    parser.add_argument("--candidate", action="append", default=[], metavar="NAME=JAR")
    args = parser.parse_args()
    data = load(args.development)
    for l, d in PAIRS:
        for key, sign in ((l, 2), (d, 1)):
            for transform in range(3):
                graph = expected(data[key], transform)
                require(
                    [a[3] for a in graph.values() if a[3]]
                    == [3 - sign if transform == 2 else sign]
                    * (2 if l == "ILE" else 1),
                    "reference hand",
                )
        require(expected(data[l], 0) == expected(data[d], 2), "mirror graph")
    require(
        digest(args.pin) == json.loads((ROOT / "reports/ccd.json").read_text())["jar"],
        "pin",
    )
    libs = {"pin": args.pin}
    for spec in args.candidate:
        k, v = spec.split("=", 1)
        require(k.isalnum() and k not in {*libs, "input", "summary"}, "label")
        libs[k] = Path(v)
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    source = out / "input.jsonl"
    ids = []
    with source.open("w") as stream:
        for row in records(data):
            ids.append(row["id"])
            stream.write(json.dumps(row) + "\n")
    require(len(set(ids)) == len(ids) == 288, "cases")
    cls = out / "classes"
    cls.mkdir()

    def cp(*items):
        return os.pathsep.join(map(str, items))

    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            cp(args.pin, args.gson),
            "-d",
            cls,
            ROOT / "validation/differential/CcdRxn.java",
        ],
        check=True,
    )
    summary = dict(input=digest(source), gson=digest(args.gson), builds={})
    for name, jar in libs.items():
        for run in ("", ".repeat"):
            dest = out / (name + run + ".jsonl")
            with source.open("rb") as inp, dest.open("wb") as f, dest.with_suffix(
                ".log"
            ).open("wb") as log:
                subprocess.run(
                    [
                        "java",
                        "-Xmx256m",
                        "-XX:ActiveProcessorCount=2",
                        "-ea",
                        "-cp",
                        cp(cls, jar, args.gson),
                        "CcdRxn",
                    ],
                    check=True,
                    stdin=inp,
                    stdout=f,
                    stderr=log,
                    timeout=120,
                )
        require(digest(dest) == digest(out / (name + ".jsonl")), "repeat " + name)
        with dest.open() as stream:
            counts = audit(
                data, ids, list(map(json.loads, stream)), out / (name + ".audit.jsonl")
            )
        summary["builds"][name] = dict(
            jar=digest(jar), observations=digest(dest), counts=counts
        )
    (out / "summary.json").write_text(
        json.dumps(summary, sort_keys=True, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
