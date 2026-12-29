"""Stereo identities of a rooted tree with two exchangeable levels."""

import argparse
from collections import Counter
from itertools import product
import json
from common import Path, jar, local, lock, read, require, run, sha, write

probe = Path("validation/regression/OddChains.java")


def node(tag, left, right):
    return (left, right) if not tag else (right, left)


def identity(word):
    root, a, b, i, j, k, l = word
    return node(root, node(a, i, j), node(b, k, l))


def mirror(word):
    return tuple(v ^ 1 for v in word)


def inputs():
    for u in product(range(2), repeat=3):
        for v in product(range(4), repeat=4):
            yield u + v


def smiles(word):
    r, a, b, i, j, k, l = word

    def tag(n):
        return "@" * (1 + (n & 1))

    def leaf(n):
        return "[C" + tag(n) + "H](" + ("F" if n < 2 else "Cl") + ")C"

    def arm(sign, x, y):
        return "[C" + tag(sign) + "](Br)(" + leaf(x) + ")" + leaf(y)

    return "I[C" + tag(r) + "](F)(" + arm(a, i, j) + ")" + arm(b, k, l)


def design():
    sets = Counter(identity(w) for w in inputs())
    require(len(sets) == 256 and set(sets.values()) == {8}, "orbit size")
    achiral = {identity(w) for w in inputs() if identity(w) == identity(mirror(w))}
    require(len(achiral) == 16, "mirror count")
    return {smiles(w): w for w in inputs()}


def collect(target, lib=jar):
    data = design()
    require(len(data) == 2048, "nonunique input")
    with target.open("wb") as stream:
        run(
            "java",
            "-Xmx384m",
            "-cp",
            lib,
            probe,
            input=("".join(s + "\n" for s in data)).encode(),
            stdout=stream,
            timeout=240,
        )


def predicted(word, order):
    require(len(order) == 19 and sorted(order) == list(range(19)), "atom order")
    r, a, b, i, j, k, l = word
    atoms = "I00C00F00"
    for arm in ((i, j), (k, l)):
        atoms += "C00Br00"
        for leaf in arm:
            atoms += "C10" + ("F00" if leaf < 2 else "Cl00") + "C30"
    edges = []
    flags = ["0"] * 19
    parity = ["0"] * 19

    def center(site, neighbours, tag, distinct):
        edges.extend(f"{site}-{v}:0" for v in neighbours if v > site)
        if distinct:
            seq = [order[v] for v in neighbours]
            odd = sum(x > y for ii, x in enumerate(seq) for y in seq[ii + 1 :]) % 2
            flags[site] = "1"
            parity[site] = "1" if odd ^ (tag & 1) else "2"

    edges.append("0-1:0")
    center(1, [0, 2, 3, 11], r, node(a, i, j) != node(b, k, l))
    center(3, [1, 4, 5, 8], a, i != j)
    center(11, [1, 12, 13, 16], b, k != l)
    for slot, leaf in zip((5, 8, 13, 16), (i, j, k, l), strict=True):
        parent = 3 if slot < 11 else 11
        center(slot, [parent, slot + 1, slot + 2], leaf, True)
    meso = identity(word) == identity(mirror(word))
    return [
        atoms,
        ",".join(sorted(edges)),
        "".join(parity),
        "".join(flags),
        str(0x20000 if meso else 0x40000),
    ]


def inspect(lines):
    by_graph, by_code = {}, {}
    for (s, w), line in zip(design().items(), lines, strict=True):
        t = line.rstrip("\n").split("\t")
        require(len(t) == 14 and s == t[0], "record key")
        require(t[1:6] == predicted(w, list(range(19))), "source " + s)
        require(t[8:13] == predicted(w, json.loads(t[7])), "decoded " + s)
        code = t[6]
        require(code and code == t[-1], "round trip")
        key = identity(w)
        require(by_graph.setdefault(key, code) == code, "split")
        require(by_code.setdefault(code, key) == key, "collision")
    require(len(by_graph) == 256, "incomplete partition")
    return len(by_graph)


def controls(lines):
    def change(index, values):
        copy = lines.copy()
        t = copy[index].rstrip("\n").split("\t")
        for k, v in values.items():
            t[k] = v
        copy[index] = "\t".join(t)
        return copy

    words = list(inputs())
    same = next(
        i for i, w in enumerate(words) if i and identity(w) == identity(words[0])
    )
    code = lines[0].split("\t")[6]
    wrong_map = list(range(19))
    wrong_map[0] = 1
    test = [
        (change(1, {6: code, 13: code}), "collision"),
        (change(same, {6: "different", 13: "different"}), "split"),
        (change(0, {7: json.dumps(wrong_map)}), "atom order"),
        (change(0, {12: str(0x20000)}), "decoded"),
        (change(0, {3: "0" * 19}), "source"),
        (change(0, {10: "0" * 19}), "decoded"),
        (change(0, {11: "1" * 19}), "decoded"),
        (change(0, {8: "C00" * 19}), "decoded"),
        (change(0, {2: "0-1:0"}), "source"),
        (change(0, {13: code + "x"}), "round trip"),
        (lines[1:], "record key"),
        (lines + lines[:1], "zip()"),
    ]
    for sample, expected in test:
        try:
            inspect(sample)
        except ValueError as error:
            require(str(error).startswith(expected), "wrong control " + str(error))
        else:
            raise AssertionError(expected)
    return len(test)


def binding():
    build = read(local / "build.json")
    require(
        build["jar"] == sha(jar) and build["inputs"]["pin"] == lock, "run build-java"
    )
    return dict(
        pin=lock["sha"],
        jar=sha(jar),
        probe=sha(probe),
        driver=sha(__file__),
        common=sha("scripts/common.py"),
    )


def rdkit_partition():
    from rdkit import Chem, rdBase

    require(rdBase.rdkitVersion == "2025.09.3", "comparison version")
    forward, inverse = {}, {}
    for s, w in design().items():
        mol = Chem.MolFromSmiles(s)
        require(mol is not None, "RDKit parse")
        code = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        key = identity(w)
        require(forward.setdefault(key, code) == code, "RDKit split")
        require(inverse.setdefault(code, key) == key, "RDKit collision")
    require(len(forward) == 256, "RDKit partition")
    return dict(version=rdBase.rdkitVersion, identities=len(inverse))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    out = local / "branched-stereo.json"
    out.unlink(missing_ok=True)
    before = binding()
    first, second = [local / f"branched-{i}.txt" for i in (1, 2)]
    for path in (first, second):
        collect(path)
    require(sha(first) == sha(second), "unstable replay")
    lines = first.read_text().splitlines(keepends=True)
    count = inspect(lines)
    rejected = controls(lines)
    require(binding() == before, "inputs changed")
    result = dict(
        **before,
        records=len(lines),
        identities=count,
        meso=sum(identity(w) == identity(mirror(w)) for w in inputs()) // 8,
        rejected=rejected,
        capture=sha(first),
    )
    if args.rdkit:
        result["comparison"] = rdkit_partition()
    write(out, result)
    print(result)


if __name__ == "__main__":
    main()
