"""Identify every field changed by each isolated torsion correction."""

from collections import Counter
import json
import math
from pathlib import Path
import struct
import sys

from ccd_vdw_input import digest, require, rows


def compare(path, left, right, allowed):
    counts = Counter()
    examples = {}
    maxima = {}
    with left.open("rb") as a, right.open("rb") as b:

        def same(size):
            x = a.read(size)
            require(len(x) == size and x == b.read(size), "different metadata or parameters")
            return x

        def integer():
            return struct.unpack(">i", same(4))[0]

        for row in rows(path):
            key = row["id"]
            n = len(row["atoms"])
            for rev in range(2):
                require(
                    same(struct.unpack(">H", same(2))[0]) == key.encode("ascii")
                    and same(1) == bytes([rev])
                    and integer() == n,
                    "header",
                )
                same(n * 4)
                same(integer() * 40)
                same(integer() * 24)
                present = not any(None in x[3:] for x in row["atoms"])
                require(same(1) == bytes([present]), "geometry")
                if not present:
                    continue
                size = 8 * (2 + 3 * n)
                for kind in ("torsion", "plane"):
                    old, new = a.read(size), b.read(size)
                    require(len(old) == len(new) == size, "short")
                    if old == new:
                        continue
                    for idx in range(2 + 3 * n):
                        off = 8 * idx
                        if old[off : off + 8] == new[off : off + 8]:
                            continue
                        field = kind + ("Total", "Heavy", "Gradient")[min(idx, 2)]
                        require(field in allowed, field)
                        x, y = [struct.unpack_from(">d", s, off)[0] for s in (old, new)]
                        require(math.isfinite(x - y), "nonfinite")
                        counts[field] += 1
                        if abs(x - y) > maxima.get(field, -1):
                            maxima[field] = abs(x - y)
                            examples[field] = [key, rev, idx, x, y]
        require(not a.read(1) and not b.read(1), "trailing")
    require(set(counts) == set(allowed), "missing change")
    return dict(
        before=digest(left),
        after=digest(right),
        counts=dict(counts),
        maximumDifference=maxima,
        examples=examples,
    )


if __name__ == "__main__":
    print(json.dumps(compare(*map(Path, sys.argv[1:4]), sys.argv[4:]), sort_keys=True, indent=2))
