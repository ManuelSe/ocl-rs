"""Independent identity and parity classes for two cyclic ligands."""

from collections import Counter
from itertools import product
import argparse
import json

from common import Path, jar, local, lock, read, require, run, sha, write

probe = Path("validation/regression/OddChains.java")


def design():
    rows = {}
    for left, right, root, a, b in product(
        range(16), range(16), range(2), range(2), range(2)
    ):
        atoms = ["I00", "C00", "Br00"]
        edges = ["0-1:0", "1-2:0"]
        sites = {}

        def link(i, j, size):
            edges.append(f"{min(i, j)}-{max(i, j)}:{size}")

        def arm(code, backwards):
            n = 5 + (code >> 3)
            start = len(atoms)
            link(1, start, 0)
            ring = []
            branches = {}
            part = ""
            for j in range(n):
                i = (-j if backwards else j) % n
                ring.append(len(atoms))
                atoms.append(f"C{1 if i in (0, 1, 3) else 2}{n}")
                if i not in (0, 1, 3):
                    part += "C"
                    continue
                bit = (code >> {0: 0, 1: 1, 3: 2}[i]) & 1
                marker = bit ^ backwards
                part += "[C" + "@" * (1 + marker) + "H]"
                if not j:
                    part += "1"
                    sites[start] = (marker, None)
                else:
                    element = "F" if i == 1 else "Cl"
                    part += "(" + element + ")"
                    branches[j] = (len(atoms), marker)
                    link(ring[-1], len(atoms), 0)
                    atoms.append(element + "00")
            for j in range(n):
                link(ring[j - 1], ring[j], n)
            sites[start] = (sites[start][0], (1, ring[-1], ring[1]))
            for j, (branch, tag) in branches.items():
                sites[ring[j]] = (tag, (ring[j - 1], branch, ring[(j + 1) % n]))
            return start, part + "1"

        l, x = arm(left, a)
        r, y = arm(right, b)
        if left != right:
            sites[1] = root, (0, 2, l, r)
        s = "I[C" + "@" * (1 + root) + "](Br)(" + x + ")" + y
        key = (right, left) if root else (left, right)
        rows[s] = (key, "".join(atoms), ",".join(sorted(edges)), sites, len(atoms))

    counts = Counter(v[0] for v in rows.values())
    require(len(counts) == 256 and set(counts.values()) == {8}, "orbit multiplicity")
    return rows


def collect(data, path, lib=jar):
    with path.open("wb") as stream:
        run(
            "java",
            "-Xmx384m",
            "-cp",
            lib,
            probe,
            "cyclic-arms",
            input=("\n".join(data) + "\n").encode(),
            stdout=stream,
            timeout=240,
        )


def expected(row, order):
    (a, b), atoms, edges, sites, count = row
    require(
        all(type(i) is int for i in order) and sorted(order) == list(range(count)),
        "map",
    )
    parity = ["0"] * count
    flags = ["0"] * count
    for i, (tag, neighbors) in sites.items():
        seq = [order[j] for j in neighbors]
        inversions = sum(x > y for k, x in enumerate(seq) for y in seq[k + 1 :])
        parity[i] = "1" if (inversions + tag) % 2 else "2"
        flags[i] = "1"
    return [
        atoms,
        edges,
        "".join(parity),
        "".join(flags),
        str(0x20000 if a ^ b == 7 else 0x40000),
    ]


def partition(pairs):
    seen, classes = {}, {}
    for key, value in pairs:
        require(value and seen.setdefault(key, value) == value, "split")
        require(classes.setdefault(value, key) == key, "collision")
    require(len(seen) == 256, "class count")
    return len(seen)


def inspect(data, lines):
    pairs = []
    for (s, row), line in zip(data.items(), lines, strict=True):
        t = line.rstrip("\n").split("\t")
        require(len(t) == 14 and t[0] == s, "record")
        require(t[1:6] == expected(row, range(row[-1])), "source")
        require(t[8:13] == expected(row, json.loads(t[7])), "decoded")
        require(t[6] == t[13], "unstable")
        pairs.append((row[0], t[6]))
    return partition(pairs)


def controls(data, lines):
    changes = [
        (0, {0: "C"}, "record"),
        (0, {3: "0" * 17}, "source"),
        (0, {7: json.dumps([0] * 17)}, "map"),
        (0, {9: ""}, "decoded"),
        (0, {10: "0" * 17}, "decoded"),
        (0, {11: "0" * 17}, "decoded"),
        (0, {12: "131072"}, "decoded"),
        (0, {13: "other"}, "unstable"),
        (1, {6: "other", 13: "other"}, "split"),
    ]
    original = lines[0].split("\t")[6]
    changes.append((8, {6: original, 13: original}, "collision"))
    for i, fields, message in changes:
        copy = lines.copy()
        values = copy[i].split("\t")
        for pos, value in fields.items():
            values[pos] = value
        copy[i] = "\t".join(values)
        try:
            inspect(data, copy)
        except ValueError as error:
            require(str(error) == message, "wrong control " + str(error))
        else:
            raise AssertionError(message)
    return len(changes)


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


def compare(data):
    from rdkit import Chem, rdBase

    require(rdBase.rdkitVersion == "2025.09.3", "comparison version")
    pairs = []
    for s, row in data.items():
        mol = Chem.MolFromSmiles(s)
        require(mol is not None, "RDKit parse")
        pairs.append(
            (row[0], Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True))
        )
    return dict(version=rdBase.rdkitVersion, identities=partition(pairs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    out = local / "cyclic-arms.json"
    out.unlink(missing_ok=True)
    inputs = binding()
    data = design()
    first, second = [local / f"cyclic-arms-{i}.tsv" for i in (1, 2)]
    for path in (first, second):
        collect(data, path)
    require(sha(first) == sha(second), "unstable replay")
    lines = first.read_text().splitlines()
    result = dict(
        **inputs,
        records=len(lines),
        identities=inspect(data, lines),
        meso=len({row[0] for row in data.values() if row[0][0] ^ row[0][1] == 7}),
        rejected=controls(data, lines),
        capture=sha(first),
    )
    if args.rdkit:
        result["comparison"] = compare(data)
    require(binding() == inputs, "inputs changed")
    write(out, result)
    print(result)


if __name__ == "__main__":
    main()
