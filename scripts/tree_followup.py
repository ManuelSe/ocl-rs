"""Controlled perturbations of the eight CCD bond-order residuals."""

from collections import Counter, defaultdict
from copy import deepcopy
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from ccd_orders import prepare, classify, rows, require, digest

SITES = {
    "7OT": [(16, 17)],
    "A1EFU": [(1, 2), (5, 19)],
    "A1L0S": [(8, 22)],
    "BOC": [],
    "CRT": [(16, 17), (26, 27)],
    "DH7": [(7, 9), (8, 10)],
    "I7D": [(9, 10)],
    "PW6": [(1, 15)],
}


def sub(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def unit(v):
    r = math.hypot(*v)
    return [x / r for x in v]


def move(row, i, j, target):
    adj = [set() for a in row["atoms"]]
    for a, b, _ in row["bonds"]:
        adj[a].add(b)
        adj[b].add(a)
    adj[i].remove(j)
    adj[j].remove(i)
    keep = {j}
    stack = [j]
    while stack:
        for k in adj[stack.pop()] - keep:
            keep.add(k)
            stack.append(k)
    require(i not in keep, "cycle")
    pos = [a[3:] for a in row["atoms"]]
    delta = sub(target, pos[j])
    for k in keep:
        row["atoms"][k][3:] = [x + y for x, y in zip(pos[k], delta, strict=True)]
    return keep


def alter(source, i, j, shift):
    row = deepcopy(source)
    pos = [a[3:] for a in row["atoms"]]
    direction = unit(sub(pos[j], pos[i]))
    move(row, i, j, [x + shift * y for x, y in zip(pos[j], direction)])
    return row


def plane(source, regular):
    row = deepcopy(source)
    pos = [a[3:] for a in row["atoms"]]
    i = 1
    j, k, l = 0, 2, 7
    u, v = sub(pos[k], pos[j]), sub(pos[l], pos[j])
    normal = unit([u[t - 2] * v[t - 1] - u[t - 1] * v[t - 2] for t in range(3)])
    height = sum(a * b for a, b in zip(sub(pos[i], pos[j]), normal))
    center = sub(pos[i], [height * x for x in normal])
    vectors = [unit(sub(pos[q], center)) for q in (j, k, l)]
    if regular:
        a = vectors[0]
        b = unit([normal[t - 2] * a[t - 1] - normal[t - 1] * a[t - 2] for t in range(3)])
        vectors = [a] + [
            [-x * 0.5 + sign * math.sqrt(0.75) * y for x, y in zip(a, b)] for sign in (1, -1)
        ]
    for q, d in zip((j, k, l), vectors):
        r = math.dist(pos[i], pos[q])
        move(row, i, q, [x + y * r for x, y in zip(center, d)])
    row["atoms"][i][3:] = center
    return row


def variants(row):
    key = row["id"]
    yield "source", row
    for number in range(128):
        change = dict(row)
        change["bonds"] = sorted(
            row["bonds"],
            key=lambda edge: sha256(f"{key}/{number}/{edge[0]}/{edge[1]}".encode()).digest(),
        )
        yield "shuffle" + str(number), change
    for i, j in SITES[key]:
        require([i, j, 2] in row["bonds"], "wrong site")
        for shift in (-0.04, -0.02, 0.02, 0.04):
            yield f"{i}-{j}/{shift}", alter(row, i, j, shift)
    if key == "BOC":
        yield "project", plane(row, False)
        yield "trigonal", plane(row, True)


def check_geometry(row, other, label):
    before, after = ([a[3:] for a in r["atoms"]] for r in (row, other))
    for i, j, _ in row["bonds"]:
        delta = math.dist(after[i], after[j]) - math.dist(before[i], before[j])
        expected = float(label.split("/")[1]) if label.startswith(f"{i}-{j}/") else 0
        require(abs(delta - expected) < 1e-12, "length")
    if label in ("project", "trigonal"):
        vectors = [unit(sub(after[q], after[1])) for q in (0, 2, 7)]
        angles = [
            math.degrees(math.acos(sum(x * y for x, y in zip(a, b))))
            for a, b in zip(vectors, vectors[1:] + vectors[:1])
        ]
        require(abs(sum(angles) - 360) < 1e-9, "projection")
        if label == "trigonal":
            require(max(abs(x - 120) for x in angles) < 1e-9, "angles")


def analyze(selected, stream):
    result = {}
    for row in selected:
        key = row["id"]
        controls = defaultdict(dict)
        counts = {k: Counter() for k in (0, 2, 4, 6)}
        for label, other in variants(row):
            check_geometry(row, other, label)
            for mode in counts:
                k, m, *items = next(stream).split()
                require(k == key + "/" + label and int(m) == mode, "identity")
                outcome = classify(row, mode, items)
                require(
                    outcome in ({"exact"}, {"order"}, {"order", "deficit"}), "unexpected outcome"
                )
                good = outcome == {"exact"}
                if label.startswith("shuffle"):
                    counts[mode][tuple(items)] += 1
                    controls["shuffledExact"][mode] = controls["shuffledExact"].get(mode, 0) + good
                else:
                    controls[label][mode] = good
        controls["distinctOutputs"] = {k: len(c) for k, c in counts.items()}
        result[key] = controls
    require(next(stream, None) is None, "extra")
    return result


if __name__ == "__main__":
    ref, probes, folder, *jars = map(Path, sys.argv[1:])
    selected = [r for r in rows(ref) if r["id"] in SITES]
    require(len(selected) == 8, "residuals")
    folder.mkdir(exist_ok=True)
    inputs = folder / "perturb.in"
    with inputs.open("w") as writer:
        for row in selected:
            for label, other in variants(row):
                print(row["id"] + "/" + label, prepare(other).split(" ", 1)[1], file=writer)
    sources = [probes / (name + ".java") for name in ("TreeFollowup", "TreeOrders")]
    subprocess.run(["javac", "-proc:none", "-cp", jars[0], "-d", folder, *sources], check=True)
    captures = {}
    for name, jar in zip(("pin", "master", "pooled", "combined"), jars, strict=True):
        for flag in ("-ea", "-da"):
            out = folder / (name + flag)
            with inputs.open("rb") as src, out.open("wb") as dest:
                task = subprocess.run(
                    [
                        "java",
                        flag,
                        "-XX:ActiveProcessorCount=2",
                        "-Xmx512m",
                        "-cp",
                        os.pathsep.join(map(str, [folder, jar])),
                        "TreeFollowup",
                    ],
                    stdin=src,
                    stdout=dest,
                    stderr=subprocess.PIPE,
                    check=True,
                )
                require(not task.stderr, "diagnostic")
            captures[name + flag] = digest(out)
    require(len(set(captures.values())) == 1, "captures")
    with out.open() as stream:
        results = analyze(selected, stream)
    print(
        json.dumps(
            dict(
                inputs=digest(inputs),
                reference=digest(ref),
                sources={s.stem: digest(s) for s in sources},
                checker=digest(Path(__file__)),
                builds=[digest(x) for x in jars],
                captures=captures,
                results=results,
            ),
            indent=2,
            sort_keys=True,
        )
    )
