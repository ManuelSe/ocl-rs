"""Post hoc angle diagnostic using plane normals, separate from the sector test."""

from collections import Counter
import math
from common import local, read, require, sha
import handed_capture as design


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


def angle(a, b, c, d):
    axis = difference(c, b)
    start = cross(difference(b, a), axis)
    end = cross(axis, difference(d, c))
    length = math.hypot(*axis)
    require(
        min(length, math.hypot(*start), math.hypot(*end)) > 0, "degenerate geometry"
    )
    return math.degrees(
        math.atan2(dot(axis, cross(start, end)) / length, dot(start, end))
    )


def main():
    path = local / "handed-1.txt"
    receipt = read(local / "handed-inputs.json")
    require(dict(**design.binding(), capture=sha(path)) == receipt, "changed capture")
    counts = {k: Counter() for k in design.cases}
    error = 0.0
    with path.open() as stream:
        for seed in design.seeds:
            for smiles, order in design.cases.items():
                for slot in range(1, 4):
                    row = next(stream).split()
                    require(
                        row[:3] == [str(slot), str(seed), smiles] and len(row) == 33,
                        "unexpected frame",
                    )
                    xyz = [tuple(map(float, row[4 + i * 4 : 7 + i * 4])) for i in order]
                    # OCL's positive torsion direction is opposite to this convention.
                    value = -angle(xyz[2], xyz[1], xyz[3], xyz[4])
                    error = max(error, abs(value - round(value)))
                    counts[smiles][round(value) % 360] += 1
        require(next(stream, None) is None, "extra frame")
    print(counts, error)


if __name__ == "__main__":
    main()
