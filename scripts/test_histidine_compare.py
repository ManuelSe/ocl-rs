"""Damage site data without relying on a failed file digest for detection."""

import json
from copy import deepcopy
from pathlib import Path
import sys

from histidine_compare import contact_data, inspect, point, require


def controls(archive, folder):
    tags = contact_data(archive)

    def load(prep):
        src = folder / f"pin-{prep}-cif-0-CHEMPLP-0-ea-1.jsonl"
        lines = src.read_text().splitlines()
        return json.loads(lines[2])[1], json.loads(lines[1])[-1]

    def check(prep, graph, flags):
        return inspect(graph, flags, "cif", tags, prep)

    n, flags = load("neutral")
    iso, initial = load("isolated")
    expected = check("neutral", n, flags)
    require(check("isolated", iso, initial) == expected, "sensitivity")
    reversed_order = deepcopy(n)
    reversed_order[1].reverse()
    require(check("neutral", reversed_order, flags) == expected, "bond order in file")

    def reject(prep, graph, obs, reason):
        try:
            check(prep, graph, obs)
        except ValueError as exc:
            require(str(exc) == reason, (reason, str(exc)))
            return
        raise AssertionError(reason)

    for index in (2, 3, 5):
        bad = deepcopy(flags)
        bad[0][index] += 1
        reject("neutral", n, bad, "site graph")
    reject("neutral", n, flags[1:], "membership")
    sites = {tags[point(a, "cif")]: i for i, a in enumerate(n[0]) if point(a, "cif") in tags}
    carbon = sites[94, "CE1"]
    imine = sites[94, "NE2"]
    bad = deepcopy(n)
    for b in bad[1]:
        if set(b[:2]) == {carbon, imine}:
            b[2] = 1
    reject("neutral", bad, flags, "neutral imine")
    bad = deepcopy(n)
    bad[0][carbon][1] = 1
    reject("neutral", bad, flags, "CE1")
    bad = deepcopy(n)
    bad[1].append(bad[1][0])
    reject("neutral", bad, flags, "link")
    bad = deepcopy(n)
    for b in bad[1]:
        if sites[94, "ND1"] in b[:2] and any(n[0][i][0] == 1 for i in b[:2]):
            b[2] = 2
    reject("neutral", bad, flags, "hydrogen topology")
    linked, orig = load("detached")
    check("detached", linked, orig)
    for b in linked[1]:
        if any(linked[0][i][0] == 30 for i in b[:2]):
            b[2] = 1
    reject("detached", linked, orig, "zinc topology")
    bad = deepcopy(n)
    k = next(i for i, a in enumerate(n[0]) if a[0] == 6 and i not in sites.values())
    bad[0][k][1] += 1
    require(check("neutral", bad, flags) != expected, "remote charge")
    print("9 malformed sites rejected, remote change detected, bond list reversal preserved")


if __name__ == "__main__":
    controls(*map(Path, sys.argv[1:]))
