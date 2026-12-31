"""Check net charge, nitrogen-bound H and aromatic atom count in DockingUtils."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import sys

TARGETS = [
    (1, 2, 5),
    (1, 2, 5),
    (0, 1, 5),
    (0, 1, 5),
    (1, 2, 0),
    (1, 2, 0),
    (0, 2, 0),
    (0, 2, 0),
    (0, 0, 0),
    (-1, 0, 0),
    (0, 2, 0),
    (0, 2, 0),
    (1, 0, 0),
    (-1, 0, 0),
    (-1, 0, 0),
    (0, 3, 0),
]
WARNING = "Cannot call unit() on a null vector. Returned (1,0,0)"


def check(raw):
    lines = raw.decode().splitlines()
    records = (tuple(map(int, line.split())) for line in lines if line != WARNING)
    counts = Counter()
    values = Counter()
    for key, row in zip(product(range(16), (7, 31, 255), range(12)), records, strict=True):
        if len(row) != 9 or row[:3] != key or row[3:6] != row[6:]:
            raise ValueError(key)
        if row[3:6] != TARGETS[key[0]]:
            counts[str(key[0])] += 1
        values[str((key[0], *row[3:6]))] += 1
    return dict(
        failures=dict(counts),
        values=dict(values),
        warnings=lines.count(WARNING),
        sha256=sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    out = {}
    for name in ("pin", "current26", "master", "docking-019", "union78", "union79"):
        a, b = [
            check((Path(sys.argv[1]) / f"{name}-{flag}.panel").read_bytes())
            for flag in ("ea", "da")
        ]
        if a != b:
            raise ValueError(name)
        out[name] = a
    print(json.dumps(out, indent=2, sort_keys=True))
