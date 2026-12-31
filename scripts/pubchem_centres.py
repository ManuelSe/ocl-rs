"""Select labelled carbon tetrahedra with local, purely atomic-number priorities."""

from collections import Counter
import json
from pathlib import Path
import sys

from pubchem_capture import SPLIT
from pubchem_split import dump, require, sha
from pubchem_graph import element


def determinant(points):
    (a, b, c), (d, e, f), (g, h, i) = [[x - y for x, y in zip(p, points[3])] for p in points[:3]]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def centres(text, counts):
    lines = text.splitlines()
    n, m = int(lines[3][:3]), int(lines[3][3:6])
    bonds = lines[4 + n : 4 + n + m]
    if not any(b[9:12] in ("  1", "  6") for b in bonds):
        return
    sites = lines[4 : 4 + n]
    adjacent = [[] for _ in sites]
    for b in bonds:
        a, j = int(b[:3]) - 1, int(b[3:6]) - 1
        order, stereo = int(b[6:9]), int(b[9:12])
        adjacent[a].append((j, order, stereo))
        adjacent[j].append((a, order, -stereo))
    for a, around in enumerate(adjacent):
        if sites[a][31:34].strip() != "C" or not any(s in (1, 6) for _, _, s in around):
            continue
        counts["marked"] += 1
        if (
            len(around) != 4
            or any(o != 1 for _, o, _ in around)
            or sum(s != 0 for _, _, s in around) != 1
        ):
            counts["coordination_or_wedges"] += 1
            continue
        z = [element(t[31:34].strip()) for t in sites]
        if any(v not in (1, 6, 7, 8, 9, 16, 17, 35, 53) for v in z) or len(lines) != 5 + n + m:
            counts["record_scope"] += 1
            continue
        if any(int(t[34:36]) or int(t[36:39]) or float(t[20:30]) for t in sites):
            counts["nonstandard"] += 1
            continue
        # For ties use directly attached atoms, repeated for multiple bonds.
        priority = {}
        points = {}
        for j, _, stereo in around:
            shell = sorted(
                [z[k] for k, order, _ in adjacent[j] if k != a for _ in range(order)], reverse=True
            )
            priority[j] = (z[j], tuple(shell))
            points[j] = [round(float(sites[j][t : t + 10]) * 10000) for t in (0, 10)]
            points[j].append({0: 0, 1: 1, 6: -1}[stereo])
        if len(set(priority.values())) != 4:
            counts["deeper_tie"] += 1
            continue
        order = sorted(priority, key=priority.get, reverse=True)
        det = determinant([points[j] for j in order])
        if not det:
            counts["planar"] += 1
            continue
        depth = 1 if len({z[j] for j in order}) == 4 else 2
        counts["shell" + str(depth)] += 1
        yield [a, order, "S" if det > 0 else "R"]


def select(data, out):
    require(sha(data / "split.json") == SPLIT, "partition")
    source = data / "development.jsonl"
    require(sha(source) == json.loads((data / "split.json").read_text())["development"], "input")
    out.mkdir(parents=True, exist_ok=False)
    counts = Counter()
    with source.open() as stream, (out / "requests.jsonl").open("x") as requests, (
        out / "predictions.jsonl"
    ).open("x") as expected:
        for line in stream:
            item = json.loads(line)
            labels = list(centres(item["mol"], counts))
            if labels:
                counts["molecules"] += 1
                print(dump(dict(id=item["id"], labels=labels)), file=expected)
                print(dump(dict(**item, sites=[r[0] for r in labels])), file=requests)
    print(counts)
    (out / "select.json").write_text(
        dump(
            dict(
                counts=counts,
                split=SPLIT,
                script=sha(Path(__file__)),
                requests=sha(out / "requests.jsonl"),
                predictions=sha(out / "predictions.jsonl"),
            )
        )
        + "\n"
    )


if __name__ == "__main__":
    select(*map(Path, sys.argv[1:]))
