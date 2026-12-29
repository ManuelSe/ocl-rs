"""Charge conservation in original and re-encoded nitro groups on the development CCD."""

import argparse
import json
import os
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from ccd_shortcuts import inputs
from common import dump, jar, pilot, require, sha, write

SOURCE = Path("validation/differential/CcdNitro.java")
ELEMENTS = {1, 6, 7, 8, 9, 17, 35, 53}


def select(row):
    atoms, bonds = row["atoms"], row["bonds"]
    if any(z not in ELEMENTS or mass or q is None for z, mass, q, *_ in atoms):
        return
    if sorted(a[2] for a in atoms if a[2]) != [-1, 1]:
        return
    n = next(i for i, a in enumerate(atoms) if a[2] == 1)
    if atoms[n][0] != 7:
        return
    neighbors = [[] for _ in atoms]
    for a, b, order in bonds:
        neighbors[a].append((b, order))
        neighbors[b].append((a, order))
    if sorted((atoms[i][0], atoms[i][2], k) for i, k in neighbors[n]) != [
        (6, 0, 1), (8, -1, 1), (8, 0, 2)
    ]:
        return
    oxygens = [i for i, _ in neighbors[n] if atoms[i][0] == 8]
    if any(len(neighbors[i]) != 1 for i in oxygens):
        return
    return dict(id=row["id"], atoms=[a[:3] for a in atoms], bonds=bonds, n=n, o=oxygens)


def assess(rows, lines):
    counts = Counter()
    changed = {}
    for row in rows:
        mask = 0
        for mode in range(8):
            result = json.loads(next(lines))
            key = row["id"], mode
            require((result["id"], result["mode"]) == key, "key or order")
            require(result["success"], f"unresolved group {key}")
            charges = result["charges"]
            n = row["n"]
            oxygen = row["o"]
            orders = result["orders"]
            require(sorted(orders) == [1, 2] and charges[n] == 1, f"nitrogen {key}")
            require(len(charges) == len(row["atoms"]), "atom count")
            require(all(q == a[2] for i, (q, a) in enumerate(zip(charges, row["atoms"]))
                        if i not in oxygen), f"other charges {key}")
            for o, order in zip(oxygen, orders, strict=True):
                if order == 1:
                    require(charges[o] == -1, f"single oxygen {key}")
                elif charges[o]:
                    require(mode >= 4 and charges[o] == -1, f"double oxygen {key}")
                    mask |= 1 << (mode - 4)
            if mode < 4:
                require(charges == [a[2] for a in row["atoms"]], "original charges")
                counts["explicit"] += 1
            else:
                counts["delocalized"] += 1
        if mask:
            changed[row["id"]] = mask
    require(next(lines, None) is None and rows, "record count")
    return dict(counts, records=len(rows), affected=len(changed),
                extraCharges=sum(x.bit_count() for x in changed.values()), masks=changed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jar", type=Path, default=jar)
    args = parser.parse_args()
    output = args.output
    files = [args.reference, args.jar, SOURCE, Path(__file__)]
    hashes = list(map(sha, files))
    inputs(args.reference)
    with args.reference.open() as stream:
        rows = [row for line in stream if (row := select(json.loads(line)))]
    output.mkdir(parents=True, exist_ok=False)
    cp = str(args.jar) + os.pathsep + (pilot / "target/cp").read_text().strip().split(os.pathsep, 1)[1]
    data = "".join(dump(row) + "\n" for row in rows)
    with TemporaryDirectory() as build:
        subprocess.run(["javac", "-proc:none", "-cp", cp, "-d", build, SOURCE], check=True)
        for i in [1, 2]:
            with (output / f"run-{i}.jsonl").open("w") as out:
                subprocess.run(["java", "-ea", "-cp", build + os.pathsep + cp, "CcdNitro"],
                               input=data, text=True, stdout=out, check=True, timeout=180)
    capture = output / "run-1.jsonl"
    require(sha(capture) == sha(output / "run-2.jsonl"), "replay drift")
    with capture.open() as stream:
        result = assess(rows, stream)
    require(hashes == list(map(sha, files)), "changed inputs")
    result.update(zip(["projection", "library", "probe", "script"], hashes))
    result["capture"] = sha(capture)
    write(output / "summary.json", result)
    print({k: v for k, v in result.items() if isinstance(v, int)})


if __name__ == "__main__":
    main()
