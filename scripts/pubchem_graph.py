"""Compare V2000 data with a Java capture in input atom order."""

import argparse
from collections import Counter
from functools import cache
import json
import math
from pathlib import Path
import struct

import gemmi
from pubchem_capture import SPLIT, READER
from pubchem_split import require, sha, dump


@cache
def element(label):
    number = gemmi.Element(label).atomic_number
    require(1 <= number <= 118, f"element {label}")
    return number


def expected(item):
    lines = item["mol"].splitlines()
    require(lines[0] == item["id"] and lines[3].endswith("V2000"), "source ID")
    n, m = int(lines[3][:3]), int(lines[3][3:6])
    atoms, bonds = [], []
    relative, absolute = set(), set()
    for i, row in enumerate(lines[4 : 4 + n]):
        label = row[31:34].strip()
        if int(row[34:36]):
            relative.add(i)
        code = int(row[36:39])
        charge = 0 if code in (0, 4) else 4 - code
        x, y, z = struct.unpack(
            "fff", struct.pack("fff", float(row[:10]), float(row[10:20]), float(row[20:30]))
        )
        atoms.append([element(label), 0, charge, x, -y, -z])
    for row in lines[4 + n : 4 + n + m]:
        a, b, v = int(row[:3]) - 1, int(row[3:6]) - 1, int(row[6:9])
        require(0 <= a < n and 0 <= b < n and a != b, "source endpoint")
        bonds.append([min(a, b), max(a, b), v])
    for row in lines[4 + n + m : -1]:
        require(row[:6] in ("M  ISO", "M  CHG", "M  RAD"), "source property")
        count, *data = map(int, row[6:].split())
        require(len(data) == 2 * count, "source length")
        for i, value in zip(data[::2], data[1::2]):
            require(1 <= i <= n, "property endpoint")
            if row.startswith("M  ISO"):
                absolute.add(i - 1)
                atoms[i - 1][1] = value
            if row.startswith("M  CHG"):
                atoms[i - 1][2] = value
    require(relative <= absolute, "mass offset without ISO")
    return atoms, sorted(bonds)


def compare(item, row):
    require(row["id"] == item["id"], "capture order")
    atoms, bonds = expected(item)
    if row["ok"] is False:
        return ["failure-" + row["error"]]
    require(row["ok"] is True and set(row) == {"id", "ok", "atoms", "bonds"}, "result schema")
    mismatch = set()
    if len(atoms) != len(row["atoms"]):
        mismatch.add("count")
    for a, b in zip(atoms, row["atoms"]):
        require(
            len(b) == 6
            and all(type(x) is int for x in b[:3])
            and all(type(x) in (int, float) and math.isfinite(x) for x in b[3:]),
            "atom",
        )
        if a[0] != b[0]:
            mismatch.add("element")
        if a[1] != b[1]:
            mismatch.add("isotope")
        if a[2] != b[2]:
            mismatch.add("charge")
        if a[3:] != b[3:]:
            mismatch.add("xyz")
    observed = []
    for a, b, v in row["bonds"]:
        require(all(type(x) is int for x in (a, b, v)), "bond")
        observed.append([min(a, b), max(a, b), v])
    observed.sort()
    if bonds != observed:
        mismatch.add("order" if [b[:2] for b in bonds] == [b[:2] for b in observed] else "edges")
    return sorted(mismatch)


def controls():
    # Labelled formate in V2000 input order. Compare to literal field values.
    from copy import deepcopy

    item = dict(
        id="test",
        mol="""test
  synthetic

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.1250    2.5000   -3.2500 H   0  0
    1.0000    2.5000   -3.2500 C   1  0
    1.5000    3.5000   -3.2500 O   0  0
    1.5000    1.5000   -3.2500 O   0  5
  1  2  1
  2  3  2
  2  4  1
M  ISO  1   2  13
M  CHG  1   4  -1
M  END
""",
    )
    row = dict(
        id="test",
        ok=True,
        atoms=[
            [1, 0, 0, 0.125, -2.5, 3.25],
            [6, 13, 0, 1, -2.5, 3.25],
            [8, 0, 0, 1.5, -3.5, 3.25],
            [8, 0, -1, 1.5, -1.5, 3.25],
        ],
        bonds=[[3, 1, 1], [1, 0, 1], [2, 1, 2]],
    )
    require(compare(item, row) == [], "field control")
    for key, i, j, val, reason in [
        ("atoms", 0, 0, 2, "element"),
        ("atoms", 1, 1, 0, "isotope"),
        ("atoms", 3, 2, 1, "charge"),
        ("atoms", 1, 3, 1.1, "xyz"),
        ("atoms", 0, 4, 2.5, "xyz"),
        ("atoms", 2, 5, -3.25, "xyz"),
        ("bonds", 0, 0, 2, "edges"),
        ("bonds", 2, 2, 1, "order"),
    ]:
        bad = deepcopy(row)
        bad[key][i][j] = val
        require(compare(item, bad) == [reason], reason)
    require(compare(item, dict(row, atoms=row["atoms"][:-1])) == ["count"], "lost atom")
    require(
        compare(item, dict(id="test", ok=False, error="molfile")) == ["failure-molfile"],
        "silent rejection",
    )
    try:
        compare(item, dict(row, id="other"))
    except ValueError as exc:
        require(str(exc) == "capture order", "wrong rejection")
    else:
        raise ValueError("misaligned CID accepted")
    return 11


def graph(folder, directory):
    ncontrols = controls()
    require(sha(folder / "split.json") == SPLIT, "split changed")
    split = json.loads((folder / "split.json").read_text())
    info = json.loads((directory / "capture.json").read_text())
    data = folder / "development.jsonl"
    target = directory / "capture-ea.jsonl"
    require(info["reader"] == sha(READER) and info["split"] == SPLIT, "capture inputs")
    require(
        sha(data) == split["development"]
        and sha(target) == info["capture"]
        and sha(directory / "capture-da.jsonl") == info["capture"],
        "capture contents",
    )
    counts, sizes = Counter(), Counter()
    cases = directory / "differences.tsv"
    with data.open() as inputs, target.open() as outputs, cases.open("w") as log:
        for record, observation in zip(inputs, outputs, strict=True):
            item, row = json.loads(record), json.loads(observation)
            differences = compare(item, row)
            n = int(item["mol"].split("\n", 4)[3][:3])
            sizes[next(limit for limit in (10, 25, 50, 100, 200, 999) if n <= limit)] += 1
            if differences:
                print(item["id"], *differences, sep="\t", file=log)
            counts[",".join(differences) or "agree"] += 1
    require(sum(counts.values()) == split["records"]["development"], "record count")
    summary = dict(
        **info,
        comparator=sha(Path(__file__)),
        controls=ncontrols,
        counts=counts,
        differences=sha(cases),
        sizes=sizes,
    )
    (directory / "graph.json").write_text(dump(summary) + "\n")
    print(directory.name, counts, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("directory", type=Path)
    graph(**vars(cli.parse_args()))
