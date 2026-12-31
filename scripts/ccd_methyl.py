"""Check isotope-induced stereocentres in mapped CCD development reactions."""

import argparse
from collections import Counter
from copy import deepcopy
from itertools import product
import json
import os
from pathlib import Path
import subprocess

import ccd_rxn as c
from ccd_sketch import digest, require

MASSES = [(0, 0), (13, 13), (13, 0), (0, 13), (13, 14), (14, 13)]
NAMES = ("VAL", "DVA", "LEU", "DLE")
COMMENT = {"embedded2", "embedded3", "code2", "code3"}


def branch(name):
    # Centre, backbone neighbour, terminal methyls, all by map number.
    return (67, 999, 71, 73) if name in NAMES[:2] else (71, 67, 73, 79)


def tagged(row, version, transform, reverse, masses, swap):
    name = row["id"]
    lines = c.block(row, version, transform, reverse)
    center, _, first, second = branch(name)
    assignment = dict(zip((first, second), masses, strict=True))
    ids = {}
    for index in range(len(row["atoms"])):
        line = index + (5 if version == 2 else 3)
        fields = lines[line].split()
        tag = int(lines[line][60:63] if version == 2 else fields[-1])
        if swap and tag in assignment:
            tag = first + second - tag
        if tag:
            ids[tag] = index + 1
        if tag not in assignment:
            continue
        mass = assignment[tag]
        if version == 2:
            lines[line] = lines[line][:60] + f"{tag:3}" + lines[line][63:]
        else:
            lines[line] = "M  V30 " + " ".join(fields[2:-1]) + f" {tag}"
            if mass:
                lines[line] += f" MASS={mass}"
    if version == 2:
        pairs = [(ids[tag], mass) for tag, mass in assignment.items() if mass]
        if pairs:
            lines.insert(-1, f"M  ISO{len(pairs):3}" + "".join(f"{i:4}{m:4}" for i, m in pairs))
    elif masses[0] != masses[1]:
        i, = [i for i, line in enumerate(lines) if "STEABS" in line]
        lines[i] = f"M  V30 MDLV30/STEABS ATOMS=(2 {ids[999]} {ids[center]})"
    return lines


def records(data):
    for name, v, t, order, swap, masses in product(NAMES, (2, 3), range(3), range(2), range(2), MASSES):
        lines = ["$RXN" if v == 2 else "$RXN V3000", "methyl", "  synthetic", "CCD coordinates",
                 "  2  2" if v == 2 else "M  V30 COUNTS 2 2"]
        for k, side in enumerate(("REACTANT", "PRODUCT")):
            if v == 3:
                lines.append("M  V30 BEGIN " + side)
            reverse = k ^ order
            parts = [tagged(data[name], v, t, reverse, masses, k and swap),
                     c.block(data["GLY"], v, t, reverse)]
            for part in reversed(parts) if reverse else parts:
                lines.extend(part)
            if v == 3:
                lines.append("M  V30 END " + side)
        if v == 3:
            lines.append("M  END")
        key = "-".join(map(str, (name, v, t, order, swap, *masses)))
        yield key, "\n".join(lines) + "\n"


def expectation(row, t, masses, swap):
    name = row["id"]
    center, parent, left, right = branch(name)
    graph = c.expected(row, t)
    require(graph[str(center)][2] == [[tag, 1] for tag in sorted((parent, left, right))], "branch")
    for tag in (left, right):
        require(graph[str(tag)] == [6, 3, [[center, 1]], 0], "terminal methyl")
    order = {999: [7, 31, 67]}
    if masses[0] != masses[1]:
        # Atomic-number comparison puts the backbone ahead of BOTH methyls.
        high, low = (left, right) if masses[0] > masses[1] else (right, left)
        order[center] = [parent, high, low]
        at = dict(zip(c.LABELS, c.ORDER[name]))
        if swap:
            at[left], at[right] = at[right], at[left]
        h, = [i+j-at[center] for i, j, _ in row["bonds"]
              if at[center] in (i, j) and row["atoms"][i+j-at[center]][0] == 1]
        xyz = c.placement(row, t)
        graph[str(center)][3] = c.handed([xyz[at[k]] for k in order[center]] + [xyz[h]])
    return graph, order, {left: masses[0], right: masses[1]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("development", "output", "gson", "pin", "cip", "encoder", "both", "master", "combined"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    data = c.load(args.development)
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    source = out / "input.jsonl"
    keys = []
    with source.open("w") as stream:
        for key, rxn in records(data):
            keys.append(key)
            stream.write(json.dumps(dict(id=key, rxn=rxn)) + "\n")
    require(len(set(keys)) == len(keys) == 576, "record count")
    require(digest(args.pin) == json.loads((c.ROOT / "reports/ccd.json").read_text())["jar"], "wrong pin")
    probe = c.ROOT / "validation/differential/CcdRxn.java"
    def cp(*items):
        return os.pathsep.join(map(str, items))
    subprocess.run(["javac", "-proc:none", "-cp", cp(args.pin, args.gson), "-d", out, probe],
                   check=True, timeout=60)
    summary = dict(input=digest(source), probe=digest(probe), gson=digest(args.gson),
                   comparator=digest(Path(__file__)), generator=digest(Path(c.__file__)), builds={})
    for mode in ("pin", "cip", "encoder", "both", "master", "combined"):
        jar = getattr(args, mode)
        for flag in ("-ea", "-da"):
            target = out / f"{mode}{flag}.jsonl"
            with source.open("rb") as text, target.open("wb") as result, target.with_suffix(".log").open("wb") as log:
                subprocess.run(["java", "-Xmx256m", "-XX:ActiveProcessorCount=2", flag, "-cp",
                                cp(out, jar, args.gson), "CcdRxn"], stdin=text, stdout=result,
                               stderr=log, check=True, timeout=300)
        require(digest(target) == digest(out / f"{mode}-ea.jsonl"), "assertion replay")
        print(mode, digest(target), flush=True)
        summary["builds"][mode] = dict(jar=digest(jar), sha=digest(target))
    audit(data, keys, out, summary)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def wanted(data, key):
    name, _, t, _, swap, a, b = key.split("-")
    masses = (int(a), int(b))
    sides = [expectation(data[name], int(t), masses, k and int(swap)) for k in range(2)]
    center = str(branch(name)[0])
    hands = [graph[center][3] for graph, _, _ in sides]
    if a == b:
        require(hands == [0, 0], "no branch stereocentre")
    else:
        require(hands[0] in (1, 2) and hands[1] == (3-hands[0] if int(swap) else hands[0]), "site exchange")
    return [(part, (c.expected(data["GLY"], int(t)), {}, {})) for part in sides]


def compare(expected, path, actual, inverted=None):
    require(isinstance(actual, list) and len(actual) == 2, "sides")
    for side, participants in zip(actual, expected, strict=True):
        require(len(side) == 2, "participants")
        pending = {0, 1}
        for molecule in side:
            tags = {atom["map"]: atom for atom in molecule}
            role = int(999 not in tags)
            require(role in pending, "role")
            pending.remove(role)
            graph, priorities, labels = participants[role]
            require(len(tags) == len(molecule) and set(tags) == set(map(int, graph)), "maps")
            for tag, atom in tags.items():
                z, nh, edges, hand = graph[str(tag)]
                require(atom["element"] == z and atom["charge"] == 0, "atom state")
                require(atom["mass"] == labels.get(tag, 0), "mass")
                require(sorted(atom["edges"]) == edges, "connectivity")
                require(atom["implicit"] + atom["explicit"] == nh, "hydrogens")
                require(atom["group"] == 0, "absolute group")
                if path.startswith("embedded"):
                    require(atom["explicit"] == 0 and atom["xyz"][2] == 0, "2D")
                else:
                    require(atom["implicit"] == 0, "explicit H")
                    if hand:
                        positions = [tags[i]["xyz"] for i in priorities[tag]] + [atom["xyz"]]
                        require(c.handed(positions) == hand, "geometry")
                observed = atom["cip"]
                if tag == inverted:
                    require(hand in (1, 2) and observed == 3 - hand, "cip-001")
                else:
                    require(observed == hand, "CIP")


def check_mode(data, key, mode, record, tally):
    require(set(record) == {*c.PATHS, "id"} and record["id"] == key, "observation identity")
    require(record["source"] == record["after"], "writer side effects")
    name, _, _, _, _, a, b = key.split("-")
    expected = wanted(data, key)
    for path in c.PATHS:
        value = record[path]
        if mode in ("pin", "cip") and path in COMMENT:
            require(value == "ArrayIndexOutOfBoundsException", "reaction-005")
            tally["reaction-005"] += 1
            continue
        if mode in ("pin", "encoder") and (a == "0") != (b == "0"):
            # The pin compares masses before exploring the next atomic shell.
            # Only the branch label may differ. Geometry must still agree.
            inverted = branch(name)[0]
            tally["cip-001"] += 1
        else:
            inverted = None
            tally["matched"] += 1
        compare(expected, path, value, inverted)


def controls(data, row):
    key = row["id"]
    require(key == "VAL-2-0-0-1-13-0", "control fixture")
    expected = wanted(data, key)
    source = row["source"]
    compare(expected, "source", source)
    for reason, tag, field, value in [
        ("mass", 71, "mass", 0), ("CIP", 67, "cip", 0), ("maps", 73, "map", 71),
        ("connectivity", 67, "edges", []), ("hydrogens", 71, "explicit", 2),
        ("absolute group", 999, "group", 1), ("atom state", 31, "charge", -1),
        ("geometry", 71, "xyz", None)
    ]:
        bad = deepcopy(source)
        atoms = {a["map"]: a for part in bad[0] for a in part}
        if reason == "geometry":
            atoms[71]["xyz"], atoms[73]["xyz"] = atoms[73]["xyz"], atoms[71]["xyz"]
        else:
            atoms[tag][field] = value
        try:
            compare(expected, "source", bad)
        except ValueError as error:
            require(str(error) == reason, "wrong control failure")
        else:
            raise ValueError("control accepted " + reason)


def audit(data, keys, out, summary):
    for mode, report in summary["builds"].items():
        counts = Counter()
        with (out / f"{mode}-ea.jsonl").open() as stream:
            for key, record in zip(keys, map(json.loads, stream), strict=True):
                check_mode(data, key, mode, record, counts)
                if key == "VAL-2-0-0-1-13-0" and mode == "both":
                    controls(data, record)
        require(counts.total() == 4608, "paths")
        report["paths"] = dict(counts)
    require(len({summary["builds"][name]["sha"] for name in ("both", "master", "combined")}) == 1,
            "corrected captures differ")


if __name__ == "__main__":
    main()
