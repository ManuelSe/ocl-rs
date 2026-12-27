"""Cross-check four development captures from ccd.py, keeping stored bond order."""

import argparse
import hashlib
import json
from contextlib import ExitStack
from pathlib import Path

import ccd
from ccd import compare, dump, require, sdf_fields, sha


def ordered(row, layout):
    require(row["ok"] is True and set(row) == {"id", "ok", "atoms", "bonds"}, "response")
    for atom in row["atoms"]:
        require(all(type(x) is int for x in atom[:3]), "atom integer fields")
        require(all(type(x) in (float, int) for x in atom[3:]), "coordinate type")
    for bond in row["bonds"]:
        require(all(type(x) is int for x in bond), "bond integer fields")
    if not layout:
        return dump(row)
    # Coordinates were generated only for all-zero records missing an ideal.
    return dump(dict(row, atoms=[a[:3] + a[5:] for a in row["atoms"]]))


def compare_four(ref, xyz, charges, layout, rows):
    require(len(rows) == 4, "four captures required")
    keys = [ordered(row, layout) for row in rows]
    require(len(set(keys)) == 1, "non-layout difference " + ref["id"])
    # Check all four against source, including excluded layout components.
    for row in rows:
        normal = compare(ref, row, xyz, charges, layout)
    return normal


def controls():
    ref = dict(id="a", atoms=[[6, 0, 0], [8, 0, 0], [6, 13, 0]], bonds=[[0, 1, 1], [1, 2, 1]])
    xyz = [[1, 0, 0], [0, 0, 0], [-1, 0, 0]]
    row = dict(ref, ok=True, atoms=[a + p for a, p in zip(ref["atoms"], xyz, strict=True)])
    moved = [a.copy() for a in row["atoms"]]
    moved[0][3:5] = [0, 1]
    rotated = dict(row, atoms=moved)
    compare_four(ref, xyz, [0]*3, True, [row, rotated, row, rotated])
    changes = [
        (False, rotated),
        (True, dict(row, id="b")),
        (True, dict(row, ok=False)),
        (True, dict(row, extra=0)),
        (True, dict(row, bonds=row["bonds"][::-1])),
        (True, dict(row, bonds=[[1, 0, 1], [1, 2, 1]])),
        (True, dict(row, bonds=[[0, 1, 2], [1, 2, 1]])),
    ]
    for i, value in enumerate([7, 12, False, float("nan"), float("inf"), 1]):
        atoms = [a.copy() for a in row["atoms"]]
        atoms[0][i] = value
        changes.append((True, dict(row, atoms=atoms)))
    for layout, bad in changes:
        try:
            compare_four(ref, xyz, [0]*3, layout, [row, row, row, bad])
        except ValueError:
            continue
        raise ValueError("accepted altered response")
    return len(changes)


def run(release, candidate):
    reference = json.loads(Path("reports/ccd-release26.json").read_text())
    require(reference["comparator"] == sha(Path(ccd.__file__)), "comparator drift")
    require(reference["reader"] == sha(Path("validation/differential/CcdReader.java")), "reader drift")
    require(reference["gemmi"] == ccd.gemmi.__version__, "Gemmi version")
    dirs = [release, candidate]
    summaries = []
    captures = []
    for folder in dirs:
        report = json.loads((folder / "summary.json").read_text())
        require(dump(dict(report, jar=reference["jar"])) == dump(reference), "summary drift")
        for name, digest in reference["inputs"].items():
            require(sha(folder / name) == digest, "changed " + name)
        summaries.append(report)
        captures.extend(folder / f"response-{i}.jsonl" for i in (1, 2))
    require(summaries[0] == reference and summaries[1]["jar"] != reference["jar"], "build pair")
    seen = set()
    counts = [0] * 6
    pairs = [(0, 1), (2, 3), (0, 2), (0, 3), (1, 2), (1, 3)]
    normal, directed = hashlib.sha256(), hashlib.sha256()
    hashes = {file: sha(file) for file in captures}
    paths = [release / "reference.jsonl", release / "requests.jsonl", *captures]
    with ExitStack() as stack:
        files = [stack.enter_context(p.open("rb")) for p in paths]
        for lines in zip(*files, strict=True):
            ref, request, *rows = map(json.loads, lines)
            key = ref["id"]
            require(key == request["id"] and key not in seen, "duplicate or misordered input")
            seen.add(key)
            xyz, charges = sdf_fields(request, ref)
            layout = any(None in a[3:] for a in ref["atoms"]) and not any(map(any, xyz))
            graph = compare_four(ref, xyz, charges, layout, rows)
            normal.update((dump(graph) + "\n").encode())
            directed.update((ordered(rows[0], layout) + "\n").encode())
            if layout:
                for i, (a, b) in enumerate(pairs):
                    counts[i] += rows[a] != rows[b]
    require(len(seen) == 41857 and normal.hexdigest() == reference["compared"], "source replay")
    require(all(sha(file) == digest for file, digest in hashes.items()), "capture drift")
    return dict(
        records=len(seen), controls=controls(), ordered=directed.hexdigest(),
        compared=normal.hexdigest(), jars=[s["jar"] for s in summaries],
        captures=list(hashes.values()), changedLayouts=counts,
        comparator=sha(Path(__file__)), sourceReport=sha(Path("reports/ccd-release26.json")),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("release", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.release, args.candidate), indent=2, sort_keys=True))
