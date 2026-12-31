"""Adversarial checks using the archived 3HS4 development record."""

import copy
import json
import sys
from pathlib import Path

from zinc_compare import archive_data, evaluate, require, match, rms


def controls(data, original):
    case = ("pin", "detached", "cif", 0, "CHEMPLP", 0)

    def score(rows):
        return evaluate(rows, case, data)

    normal = score(original)
    lig, zn, other, edges = data
    native = match(original[0][4], 0, "cif", edges, False)
    require(rms(native, lig[701]) == 0, "native")
    require(all(rms(native, lig[k]) > 2 for k in (702, 703)), "other")
    swapped = copy.deepcopy(original)
    swapped[0][4][0][8], swapped[0][4][0][9] = swapped[0][4][0][9], swapped[0][4][0][8]
    swapped[2][2] = swapped[0][4]
    require(score(swapped) == normal, "O exchange")
    fewer = copy.deepcopy(original)
    fewer.pop(-2)
    fewer[-1][1] -= 1
    require(score(fewer)["missing"] == 1, "missing pose")

    def change(path, value):
        rows = copy.deepcopy(original)
        it = rows
        for k in path[:-1]:
            it = it[k]
        it[path[-1]] = value
        return rows

    (z,) = [i for i, a in enumerate(original[1][1][0]) if a[0] == 30]
    for n, rows in enumerate(
        [
            original[:-1],
            change([0, 4, 0, 4, 3], lig[702]["N1"][0]),
            change([1, 1, 0, z, 5], zn[-1] + 0.02),
            change([2, 1], False),
            change([3, 3, 0, 0, 3], float("nan")),
            change([3, 3, 0, 0, 1], 2),
            change([3, 3, 1, 0, 2], 3),
            change([3, 1], float("inf")),
            change([4, 1], original[3][1] - 1),
            change([4, 2], {}),
            change([-1, 1], 3),
            change([0, 5, 0, 0, 2], 17),
        ]
    ):
        try:
            score(rows)
        except ValueError:
            continue
        raise AssertionError(n)
    print(n + 1, "rejected")


if __name__ == "__main__":
    controls(
        archive_data(Path(sys.argv[1])),
        list(map(json.loads, Path(sys.argv[2]).read_text().splitlines())),
    )
