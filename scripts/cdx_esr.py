"""Optional binary CDX test for a baseline JAR and its isolated OR correction."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

PROBE = (
    Path(__file__).resolve().parents[1]
    / "validation/differential/CdxEnhancedGroups.java"
)
NODE, TYPE, GROUP = 0x8004, 0x0446, 0x0447
ABS, AND, OR = range(3)  # OCL identifiers in the fixture names
WIRE = {ABS: 2, AND: 4, OR: 3}  # CDX SDK


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cases():
    for prep, left, first in product(range(5), WIRE, range(2)):
        yield f"{prep}_{left}_-1_{first}_0_0", {1: (left, 1)}
        for right, second in product(WIRE, range(2)):
            for split in range(2 if left == right != ABS else 1):
                yield f"{prep}_{left}_{right}_{first}_{second}_{split}", {
                    1: (left, 1),
                    4: (right, 1 + split),
                }


def decode(data):
    """Read the small-object subset emitted here. Preserve all bytes except property order."""
    pos = 0
    nodes = []

    def take(size):
        nonlocal pos
        pos += size
        require(pos <= len(data), "truncated CDX")
        return data[pos - size : pos]

    def word():
        return int.from_bytes(take(2), "little")

    def read_object(tag):
        props, children = {}, []
        while field := word():
            if field >= 0x8000:
                children.append((take(4), read_object(field)))
                continue
            size = word()
            require(
                size != 65535 and field not in props, "extended or duplicate property"
            )
            require(tag == NODE or field not in (TYPE, GROUP), "stereo outside atom")
            props[field] = (pos, take(size))
        if tag == NODE:
            nodes.append(props)
        return tag, {k: raw for k, (_, raw) in props.items()}, children

    header = take(28)
    require(header[:8] == b"VjCD0100", "missing CDX signature")
    tree = read_object(0x8000)
    require(pos == len(data), "trailing CDX data")
    return nodes, (header, tree)


def check_fields(data, centers, reaction, before):
    nodes, tree = decode(data)
    size = 5 if len(centers) == 1 else 7
    require(len(nodes) == size * (2 if reaction else 1), "atom count")
    edits = []
    for i, props in enumerate(nodes):
        index = i % size
        if index not in centers:
            require(TYPE not in props and GROUP not in props, f"unexpected center {i}")
            continue
        mode, group = centers[index]
        offset, raw = props[TYPE]
        expected = 5 if before and mode == OR else WIRE[mode]
        require(raw == bytes([expected]), f"atom {i} expected {expected}, got {raw!r}")
        if mode == ABS:
            require(GROUP not in props, f"absolute atom {i} has group")
        else:
            require(
                props[GROUP][1] == group.to_bytes(2, "little"), f"group at atom {i}"
            )
        if before and mode == OR:
            edits.append(offset)
    return edits, tree


def compare(app, error, before, after, centers, reaction, counts):
    edits, _ = check_fields(before, centers, reaction, True)
    _, actual = check_fields(after, centers, reaction, False)
    normalized = bytearray(before)
    for offset in edits:
        normalized[offset] = WIRE[OR]
    require(decode(bytes(normalized))[1] == actual, "change outside OR type")
    kind = "reaction" if reaction else "molecule"
    counts[kind + (" OR" if edits else " control")] += 1
    counts[kind + " edits"] += len(edits)
    if reaction:
        return
    for label, data in (("before", before), ("after", after)):
        rejected = edits and label == "before"
        try:
            molecule = app.loadMoleculeFromBuffer(data)
        except error as exc:
            if not rejected or "_Map_base::at" not in str(exc):
                raise
            counts["Indigo rejected before"] += 1
            continue
        require(not rejected, "Indigo accepted ORIGINAL OR value")
        seen = {
            a.index(): (a.stereocenterType(), a.stereocenterGroup())
            for a in molecule.iterateStereocenters()
        }
        require(seen.keys() == centers.keys(), f"Indigo centers {seen}")
        for index, (mode, group) in centers.items():
            require(
                seen[index][0] == (app.ABS, app.AND, app.OR)[mode],
                f"Indigo type {seen}",
            )
            require(mode == ABS or seen[index][1] == group, f"Indigo group {seen}")
        counts["Indigo read " + label] += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("before", "after", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    from indigo import Indigo, IndigoException

    app = Indigo()
    builds = {"before": args.before, "after": args.after}
    hashes = {
        key: sha256(path.read_bytes()).hexdigest()
        for key, path in {**builds, "probe": PROBE, "script": Path(__file__)}.items()
    }
    args.output.mkdir(parents=True)
    names = {key + suffix for key, _ in cases() for suffix in (".cdx", ".r.cdx")}
    with TemporaryDirectory() as classes:
        subprocess.run(
            [
                "javac",
                "-J-XX:ActiveProcessorCount=2",
                "-proc:none",
                "-cp",
                args.before,
                "-d",
                classes,
                PROBE,
            ],
            check=True,
        )
        for label, library in builds.items():
            root = args.output / label
            subprocess.run(
                [
                    "java",
                    "-ea",
                    "-Xmx256m",
                    "-XX:ActiveProcessorCount=2",
                    "-Djava.awt.headless=true",
                    "-cp",
                    classes + os.pathsep + str(library),
                    PROBE.stem,
                    root,
                ],
                check=True,
            )
            require(
                {p.name for p in root.iterdir()} == names,
                f"unexpected files in {label}",
            )
    counts = Counter()
    for key, centers in cases():
        for reaction in (False, True):
            name = key + (".r.cdx" if reaction else ".cdx")
            pair = [(args.output / label / name).read_bytes() for label in builds]
            try:
                compare(app, IndigoException, *pair, centers, reaction, counts)
            except Exception as exc:
                raise ValueError(f"{name} failed: {exc}") from exc
    require(
        counts
        == {
            "molecule OR": 130,
            "reaction OR": 130,
            "molecule control": 120,
            "reaction control": 120,
            "molecule edits": 170,
            "reaction edits": 340,
            "Indigo rejected before": 130,
            "Indigo read before": 120,
            "Indigo read after": 250,
        },
        counts,
    )
    summary = (
        json.dumps(
            {"sha256": hashes, "indigo": app.version(), "counts": counts},
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    (args.output / "summary.json").write_text(summary, encoding="utf-8")
    print(summary, end="")


if __name__ == "__main__":
    main()
