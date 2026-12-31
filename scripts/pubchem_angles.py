"""Compare the radial and angular interpretations of a single outward wedge."""

from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

from pubchem_centres import determinant
from pubchem_split import dump, require, sha


def direction(rays):
    # Sort the three unwedged directions around the centre. When the fourth
    # priority points away, a clockwise cycle of 1,2,3 corresponds to R.
    (index,) = [i for i, p in enumerate(rays) if p[2]]
    flat = [i for i in range(4) if i != index]
    unclear = False
    for i, j in combinations(flat, 2):
        x, y, _ = rays[i]
        u, v, _ = rays[j]
        if x * u + y * v > 0:
            if x * v == y * u:
                return "-", "coincident"
            if abs(x * v - y * u) <= abs(x) + abs(y) + abs(u) + abs(v) + 2:
                unclear = True
    sequence = sorted(flat, key=lambda i: math.atan2(rays[i][1], rays[i][0])) + [index]
    odd = sum(i > j for i, j in combinations(sequence, 2)) % 2
    hand = "R" if odd ^ (rays[index][2] > 0) else "S"
    return hand, "rounding" if unclear else "separate"


def notation(text):
    lines = text.splitlines()
    n, m = int(lines[3][:3]), int(lines[3][3:6])
    sign = {
        (int(s[:3]) - 1, int(s[3:6]) - 1): 1 if int(s[9:12]) == 1 else -1
        for s in lines[4 + n : 4 + n + m]
        if int(s[9:12]) in (1, 6)
    }
    points = [
        (round(float(s[:10]) * 10000), round(float(s[10:20]) * 10000)) for s in lines[4 : 4 + n]
    ]
    return sign, points


def rdkit(item):
    m = Chem.MolFromMolBlock(item["mol"], sanitize=False, removeHs=False, strictParsing=True)
    require(m is not None, "other reader failed")
    m.UpdatePropertyCache(strict=False)
    rdCIPLabeler.AssignCIPLabels(m, atomsToLabel=item["sites"])
    return [
        a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else "-"
        for a in (m.GetAtomWithIdx(i) for i in item["sites"])
    ]


def control():
    flat = [[2, 0, 0], [0, 3, 0], [-2, -1, 0]]
    require(direction(flat + [[0, -1, -1]])[0] == "S", "away")
    require(direction(flat + [[0, -1, 1]])[0] == "R", "toward")
    require(direction([flat[0], flat[2], flat[1], [0, -1, 1]])[0] == "S", "exchange")
    require(direction([flat[0], flat[1], [4, 0, 0], [0, -1, 1]])[0] == "-", "coincident")


def compare(folder, out):
    control()
    meta = json.loads((folder / "select.json").read_text())
    q = folder / "requests.jsonl"
    ref = folder / "predictions.jsonl"
    require(sha(q) == meta["requests"] and sha(ref) == meta["predictions"], "selected inputs")
    capture = folder / "pin-ea.jsonl"
    digest = sha(capture)
    for build in ("pin", "master", "combined"):
        for flag in ("ea", "da"):
            require(sha(folder / f"{build}-{flag}.jsonl") == digest, "Java replay")
    out.mkdir(parents=True, exist_ok=False)
    angles, radial, states = Counter(), Counter(), Counter()
    n = 0
    with q.open() as requests, ref.open() as truth, capture.open() as java, (
        out / "sites.jsonl"
    ).open("x") as records:
        for a, b, c in zip(requests, truth, java, strict=True):
            item, expected = json.loads(a), json.loads(b)
            key, observed = json.loads(c)
            require(item["id"] == expected["id"] == key, "order")
            sign, xy = notation(item["mol"])
            rows = []
            n += 1
            for site, (i, priority, h), (j, w, u), r in zip(
                item["sites"], expected["labels"], observed, rdkit(item), strict=True
            ):
                require(site == i == j, "site map")
                rays = [
                    [xy[k][0] - xy[i][0], xy[k][1] - xy[i][1], sign.get((i, k), 0)]
                    for k in priority
                ]
                require(all(x or y for x, y, _ in rays), "zero bond")
                hand, precision = direction(rays)
                require(h == ("S" if determinant(rays) > 0 else "R"), "radial sign")
                radial["agree" if h == w else "different"] += 1
                angles["agree" if hand == w else "undefined" if hand == "-" else "different"] += 1
                states[
                    precision + "/" + ("agree" if r == w else "missing" if r == "-" else "other")
                ] += 1
                require(w == u and w in ("R", "S"), "Java round trip")
                rows.append([site, h, hand, precision, r, w, u])
            print(dump([key, rows]), file=records)
    require(n == meta["counts"]["molecules"], "record count")
    result = dict(
        selection=meta,
        rdkit=rdBase.rdkitVersion,
        angular=angles,
        radial=radial,
        states=states,
        capture=digest,
        comparator=sha(Path(__file__)),
        sites=sha(out / "sites.jsonl"),
    )
    (out / "results.json").write_text(dump(result) + "\n")
    print(radial, angles, states)


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
