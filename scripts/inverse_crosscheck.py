"""Recount all inverse paths with RDKit geometry and fixed peak windows."""

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys

from rdkit import rdBase
from rdkit.Geometry import ComputeSignedDihedralAngle, Point3D

PEAKS = {"OF": (289,), "IO": (186, 293), "SO": (62, 182, 282, 300)}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def state(row, group, reverse, reflected):
    if row[4:] == ["exhausted"]:
        return "-"
    check(len(row) == 34, "length")
    points = [Point3D(*map(float, row[i : i + 3])) for i in range(5, 24, 4)]
    if reverse:
        z, center, methyl, bridge, x = points
    else:
        x, bridge, center, methyl, z = points
    triple = (methyl - center).CrossProduct(z - center).DotProduct(bridge - center)
    check((-triple if reflected else triple) > 0, "hand")
    angle = math.degrees(ComputeSignedDihedralAngle(z, center, bridge, x))
    cod = (angle if reflected else -angle) % 360
    # This additional diagnostic is valid only for exact library peaks.
    for label, peak in zip("ABCD", PEAKS[group]):
        if abs(cod - peak) < 1e-7:
            return label
    raise ValueError("off peak")


def recount(raw, report):
    sequences = {
        f"{key}/{policy}": [Counter() for _ in range(4)]
        for key in PEAKS
        for policy in ("pure", "adaptive")
    }
    digest = hashlib.sha256()
    slots = Counter()
    with raw.open("rb") as lines:
        for i in range(12288):
            seed = str(
                int(hashlib.sha256(f"ocl-inverse-paths-v1/{i}".encode()).hexdigest()[:12], 16)
            )
            for group in PEAKS:
                x, z = group
                for j, smiles in enumerate(
                    (
                        x + "C[C@H](C)" + z,
                        z + "[C@@H](C)C" + x,
                        x + "C[C@@H](C)" + z,
                        z + "[C@H](C)C" + x,
                    )
                ):
                    for code, policy in (("2", "pure"), ("4", "adaptive")):
                        path = ""
                        for k in "1234":
                            line = lines.readline()
                            digest.update(line)
                            row = line.decode("ascii").split()
                            check(row[:4] == [code, k, seed, smiles], "identity")
                            path += state(row, group, j in (1, 3), j >= 2)
                        check(path.rstrip("-") and "-" not in path.rstrip("-"), "exhaustion")
                        sequences[group + "/" + policy][j][path] += 1
                        slots.update(path)
        check(not lines.readline(), "trailing data")
    check(sequences == report["sequences"], "path counts")
    check(digest.hexdigest() == report["inputs"]["capture"], "capture")
    return {
        "slots": slots,
        "rdkit": rdBase.rdkitVersion,
        "capture": digest.hexdigest(),
        "checker": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    raw, summary = map(Path, sys.argv[1:])
    print(json.dumps(recount(raw, json.loads(summary.read_bytes())), indent=2, sort_keys=True))
