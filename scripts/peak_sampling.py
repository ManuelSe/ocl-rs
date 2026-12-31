"""Measure the coordinate impact of a single changed torsion range."""

from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

TAGS = ("current26", "torsion-007", "torsion-group-006", "master", "source", "union94", "union95")


def aligned(a, b):
    # Align index-matched row vectors with translations and proper rotations only.
    x = a - a.mean(axis=1, keepdims=True)
    y = b - b.mean(axis=1, keepdims=True)
    u, _, v = np.linalg.svd(x.transpose(0, 2, 1) @ y)
    u[:, :, 2] *= np.sign(np.linalg.det(u @ v))[:, None]
    return np.sqrt(((x @ u @ v - y) ** 2).sum(axis=2).mean(axis=1))


def read(rows):
    out = []
    for tail in ("O", "OC"):
        for mirror in (False, True):
            key = "C[C" + ("@@" if mirror else "@") + "](C(" + tail + ")=O)(N)O"
            atom_count = 14 if tail == "O" else 17
            frames = []
            for mode in range(1, 5):
                for seed in range(1, 33):
                    fields = next(rows, "").split()
                    if fields[:3] != [key, str(mode), str(seed)]:
                        raise ValueError("schedule")
                    row = np.array([float.fromhex(v) for v in fields[3:]]).reshape(
                        5, 1 + atom_count * 3
                    )
                    if not np.isfinite(row).all():
                        raise ValueError("not finite")
                    frames.extend(row)
            arr = np.stack(frames)
            angles = arr[:, 0]
            if (abs(angles) > 180).any():
                raise ValueError("angle domain")
            centers = np.rint(angles).astype(int) % 360
            expected = [19, 96, 232, 268, 352] if mirror else [1, 17, 56, 106, 183]
            if not (np.sort(centers.reshape(-1, 5), axis=1) == expected).all():
                raise ValueError("center set")
            out.append((key, centers, arr[:, 1:].reshape(640, atom_count, 3)))
    if next(rows, None) is not None:
        raise ValueError("extra row")
    return out


def compare(left, right):
    table = {}
    for (key, a, x), (other, b, y) in zip(left, right, strict=True):
        if key != other:
            raise ValueError("molecule")
        n = 6 if x.shape[1] == 14 else 7
        heavy = aligned(x[:, :n], y[:, :n])
        all_atoms = aligned(x, y)
        table[key] = dict(
            poses=len(a),
            differentCenter=int((a != b).sum()),
            differentCoordinates=int(np.any(x != y, axis=(1, 2)).sum()),
            heavyMax=round(float(heavy.max()), 7),
            allMax=round(float(all_atoms.max()), 7),
        )
    return table


def run(folder):
    records = {}
    hashes = {}
    for k in TAGS:
        data = (folder / f"{k}-ea.poses").read_bytes()
        if data != (folder / f"{k}-da.poses").read_bytes():
            raise ValueError("assertion drift")
        records[k] = read(iter(data.decode().splitlines()))
        hashes[k] = sha256(data).hexdigest()
    out = {}
    for a, b in [
        ("current26", "torsion-007"),
        ("current26", "torsion-group-006"),
        ("union94", "union95"),
    ]:
        out[a + "/" + b] = compare(records[a], records[b])
    return dict(numpy=np.__version__, files=hashes, effects=out)


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2, sort_keys=True, allow_nan=False))
