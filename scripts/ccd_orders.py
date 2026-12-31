"""Check bond order recovery on the 1,802 acyclic development graphs."""

from collections import Counter, deque
from pathlib import Path
import json
import sys
from ccd_vdw_input import rows, require, digest
from ccd_mmff import VALENCE


def solve(numbers, edges):
    adj = [set() for z in numbers]
    remaining = [VALENCE[z] for z in numbers]
    for i, j in edges:
        require(i < j and j not in adj[i], "edge")
        adj[i].add(j)
        adj[j].add(i)
    queue = deque(i for i, near in enumerate(adj) if len(near) == 1)
    orders = {}
    while queue:
        i = queue.popleft()
        if not adj[i]:
            continue
        j = adj[i].pop()
        adj[j].remove(i)
        order = remaining[i]
        require(1 <= order <= 3 and remaining[j] >= order, "leaf valence")
        remaining[j] -= order
        remaining[i] = 0
        orders[min(i, j), max(i, j)] = order
        if len(adj[j]) == 1:
            queue.append(j)
    require(len(orders) == len(numbers) - 1 and not any(remaining), "not a saturated tree")
    return orders


def prepare(row):
    atoms = row["atoms"]
    numbers = [a[0] for a in atoms]
    expected = {(i, j): v for i, j, v in row["bonds"]}
    orders = solve(numbers, expected.keys())
    require(orders == expected, "CCD multiplicity")
    return " ".join(
        map(
            str,
            [
                row["id"],
                len(atoms),
                *(x for z, iso, q, *xyz in atoms for x in [z, *xyz]),
                *(v for edge in expected for v in edge),
            ],
        )
    )


def classify(row, mode, items):
    numbers = [a[0] for a in row["atoms"]]
    keep = {i for i, z in enumerate(numbers) if z != 1 or mode & 2}
    if any(None in row["atoms"][i][3:] for i in keep):
        require(items == ["missing"], "absent coordinates")
        return {"missing"}
    require(items != ["missing"], "unexpected omission")
    if items and items[0].startswith("!"):
        return {"exception", items[0]}
    charges = {}
    bonds = {}
    valence = Counter()
    for pair in items:
        key, value = pair.split("=")
        v = int(value)
        if "-" in key:
            i, j = map(int, key.split("-"))
            require(i < j and {i, j} <= keep and (i, j) not in bonds and v in (1, 2, 3), "bond")
            bonds[i, j] = v
            valence[i] += v
            valence[j] += v
        else:
            i = int(key)
            require(i in keep and i not in charges and v != 0, "charge")
            charges[i] = v
    expected = {(i, j): v for i, j, v in row["bonds"] if i in keep and j in keep}
    flags = set()
    if charges:
        flags.add("charge")
    if sum(charges.values()):
        flags.add("netCharge")
    if bonds.keys() != expected.keys():
        flags.add("connectivity")
    elif bonds != expected:
        flags.add("order")
    for i in keep:
        available = VALENCE[numbers[i]] + charges.get(i, 0)
        if valence[i] > available:
            flags.add("excess")
        if mode & 2 and valence[i] < available:
            flags.add("deficit")
    if expected == bonds and not charges:
        flags.add("exact")
    return flags


def analyze(src, output):
    bymode = [Counter() for i in range(16)]
    changes = Counter()
    cases = {}
    with output.open() as stream:
        for row in rows(src):
            name = row["id"]
            prepare(row)
            data = []
            flags = []
            for mode in range(16):
                label, m, *items = next(stream).split()
                require(label == name and int(m) == mode, "order")
                data.append(items)
                f = classify(row, mode, items)
                flags.append(f)
                bymode[mode].update(f)
            reasons = set().union(*flags) - {"exact"}
            for bit, kind in [(1, "connectivityMode"), (4, "index"), (8, "rigid")]:
                for mode in range(16):
                    if not mode & bit and data[mode] != data[mode | bit]:
                        changes[kind] += 1
                        reasons.add(kind)
            if reasons:
                cases[name] = sorted(reasons)
        require(next(stream, None) is None, "extra")
    return dict(modes=bymode, changedPairs=changes, affected=cases)


BUILDS = (
    "pin",
    "parent",
    "master",
    "formyl",
    "alkyne",
    "pooled",
    "combinedBefore",
    "combinedAfter",
)
CORRECTED = {"alkyne", "pooled", "combinedAfter"}


def grid_changes(before, after):
    from itertools import product

    indices = product(
        (9, 17, 35, 53), (110, 120, 152, 155, 160, 165, 170, 175, 180), (1.2, 1.34, 1.45, 1.55)
    )
    changes = Counter()
    for key, u, v in zip(indices, before, after, strict=True):
        a, b = u.split(), v.split()
        require(
            len(a) == len(b) == 6 and tuple(map(float, a[:3])) == key and a[:3] == b[:3],
            "grid identity",
        )
        require(all(x[3] == x[5] == "1" and x[4] in ("1", "2", "3") for x in (a, b)), "orders")
        if a != b:
            changes[f"{key[2]} {a[4]} to {b[4]}"] += 1
    return changes


def capture(src, java, folder, jars):
    from subprocess import run, PIPE
    import os

    folder.mkdir(parents=True, exist_ok=True)
    probes = [java / f"{name}.java" for name in ("TreeOrders", "HaloGrid")]
    require(len(jars) == len(BUILDS), "eight jars")
    run(["javac", "-proc:none", "-cp", jars[0], "-d", folder, *probes], check=True)
    inputs = folder / "orders.in"
    with inputs.open("w") as writer:
        for row in rows(src):
            print(prepare(row), file=writer)
    outputs = {}
    for key, jar in zip(BUILDS, jars, strict=True):
        outputs[key] = {"jar": digest(jar)}
        for probe in probes:
            output = folder / f"{key}-{probe.stem}"
            for mode in ("-ea", "-da"):
                path = Path(str(output) + mode)
                with inputs.open("rb") as reader, path.open("wb") as writer:
                    result = run(
                        [
                            "java",
                            mode,
                            "-Xmx512m",
                            "-XX:ActiveProcessorCount=2",
                            "-cp",
                            os.pathsep.join(map(str, [folder, jar])),
                            probe.stem,
                        ],
                        stdin=reader,
                        stdout=writer,
                        stderr=PIPE,
                        check=True,
                        timeout=600,
                    )
                    require(not result.stderr, "probe stderr")
                if mode == "-ea":
                    outputs[key][probe.stem] = digest(path)
                else:
                    require(outputs[key][probe.stem] == digest(path), "assertion dependence")
    for key in BUILDS:
        base = "alkyne" if key in CORRECTED else "pin"
        for probe in probes:
            label = probe.stem
            require(outputs[key][label] == outputs[base][label], "build difference " + key)
    pin = folder / "pin-TreeOrders-ea"
    fix = folder / "alkyne-TreeOrders-ea"
    changed = Counter()
    with pin.open() as a, fix.open() as b:
        for u, v in zip(a, b, strict=True):
            if u != v:
                changed[u.split()[0]] += 1
    with (folder / "pin-HaloGrid-ea").open() as a, (folder / "alkyne-HaloGrid-ea").open() as b:
        grid = grid_changes(a, b)
    baseline = analyze(src, pin)
    corrected = analyze(src, fix)
    require(
        set(changed) == set(baseline["affected"]) - set(corrected["affected"]),
        "unresolved changed records",
    )
    return dict(
        source=digest(src),
        inputs=digest(inputs),
        checker=digest(Path(__file__)),
        probes={x.stem: digest(x) for x in probes},
        builds=outputs,
        pin=baseline,
        corrected=corrected,
        grid=grid,
        changed=changed,
    )


if __name__ == "__main__":
    source, java, folder, *jars = map(Path, sys.argv[1:])
    report = capture(source, java, folder, jars)
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
    if any(set(v) - {"missing"} for v in report["corrected"]["affected"].values()):
        sys.exit(2)
