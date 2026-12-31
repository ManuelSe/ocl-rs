"""Quotient four equal arms by S4 and check graph, mapped parity and chirality."""

from collections import defaultdict, Counter
import json
import math
import sys
import hashlib
from itertools import product
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def configurations(n):
    return product(range(2), *(range(1 << n) for _ in range(4)))


def smiles(k, n):
    def tag(v):
        return "@" * (1 + (v & 1))

    def arm(v):
        return "".join(f"[C{tag(v>>i)}H]({x})" for i, x in enumerate(("F", "Cl", "Br")[:n])) + "C"

    return f"[C{tag(k[0])}]" + "".join("(" + arm(v) + ")" for v in k[1:4]) + arm(k[4])


def reflection(k, n):
    return (k[0] ^ 1, *(v ^ ((1 << n) - 1) for v in k[1:]))


def sign(v):
    return sum(a > b for j, a in enumerate(v) for b in v[j + 1 :]) % 2


def identity(k):
    v = k[1:]
    return (tuple(sorted(v)), (k[0] ^ sign(v)) if len(set(v)) == 4 else -1)


def graph(n):
    atoms = "C00" + ("".join("C10" + x + "00" for x in ("F", "Cl", "Br")[:n]) + "C30") * 4
    start = [1 + i * (2 * n + 1) for i in range(4)]
    edges = []
    stereo = {0: start}
    for a in start:
        edges.append((0, a))
        for i in range(a, a + 2 * n, 2):
            edges.extend(((i, i + 1), (i, i + 2)))
            stereo[i] = [0 if i == a else i - 2, i + 1, i + 2]
    return atoms, ",".join(sorted(f"{a}-{b}:0" for a, b in edges)), stereo


def classify(k, n, record, order, errors, stage):
    atoms, edges, parities, flags, chir = record
    atomstr, edgekeys, sites = graph(n)
    require(atoms == atomstr and edges == edgekeys, "graph")
    count = 1 + 4 * (2 * n + 1)
    require(
        len(flags) == 3 * count and len(parities) == count and sorted(order) == list(range(count)),
        "mapping",
    )
    target = {
        i: 1 - ((v >> j) & 1)
        for a, v in zip(sites[0], k[1:], strict=True)
        for j, i in enumerate(range(a, a + 2 * n, 2))
    }
    if len(set(k[1:])) == 4:
        target[0] = 1 - k[0]
    wrong = set()
    for i in range(count):
        v = 0
        if i in target:
            v = 1 + (target[i] ^ sign([order[j] for j in sites[i]]))
        if parities[i] != str(v):
            wrong.add("arm" if i else "root")
        if flags[3 * i : 3 * i + 3] != (("1" if i in target else "0") + "-0"):
            wrong.add("stereoFlags")
    meso = identity(k) == identity(reflection(k, n))
    if int(chir) != (0x20000 if meso else 0x40000):
        wrong.add("chirality")
    for kind in sorted(wrong):
        errors[stage + kind] += 1


def study(n, lines=None):
    forward = defaultdict(set)
    reverse = defaultdict(set)
    errors = Counter()
    for k in configurations(n):
        text = smiles(k, n)
        if lines is None:
            from rdkit import Chem, rdBase

            require(rdBase.rdkitVersion == "2025.09.3", "version")
            code = Chem.MolToSmiles(Chem.MolFromSmiles(text))
        else:
            row = next(lines).rstrip("\n").split("\t")
            require(len(row) == 14 and row[0] == text, "input")
            positions = json.loads(row[7])
            classify(k, n, row[1:6], list(range(len(positions))), errors, "original/")
            classify(k, n, row[8:13], positions, errors, "decoded/")
            code = row[6]
            if code != row[13]:
                errors["reencoded"] += 1
        forward[identity(k)].add(code)
        reverse[code].add(identity(k))
    m = 1 << n
    require(len(forward) == math.comb(m + 3, 4) + math.comb(m, 4), "size")
    return dict(
        expected=len(forward),
        observed=len(reverse),
        splits=sum(len(v) > 1 for v in forward.values()),
        collisions=sum(len(v) > 1 for v in reverse.values()),
        errors=errors,
    )


if __name__ == "__main__":
    if sys.argv[1] == "inputs":
        for n in (2, 3):
            for k in configurations(n):
                print(smiles(k, n))
    elif sys.argv[1] == "rdkit":
        print(json.dumps([study(n) for n in (2, 3)], indent=2, sort_keys=True))
    else:
        result = {}
        for file in map(Path, sys.argv[1:]):
            with file.open() as stream:
                data = [study(n, stream) for n in (2, 3)]
                require(not stream.read(), "suffix")
            result[file.name] = dict(
                arms=data, sha256=hashlib.sha256(file.read_bytes()).hexdigest()
            )
        print(json.dumps(result, indent=2, sort_keys=True))
        sys.exit(
            int(
                any(
                    v["errors"] or v["splits"] or v["collisions"]
                    for item in result.values()
                    for v in item["arms"]
                )
            )
        )
