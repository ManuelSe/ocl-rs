"""Exact stereochemical partitions on cycles without constitutional reflections."""

import argparse
import json
from itertools import product
from math import gcd
from common import Path, local, jar, require, run, sha, write
from ring_corpus import binding, register

probe = Path(__file__).resolve().parents[1] / "validation/regression/StereoRings.java"

elements = ("F", "Cl", "Br")


def rotations(word):
    for i in range(len(word)):
        yield word[i:] + word[:i]


def mirror(sites):
    return tuple(x ^ 1 for x in sites)


def orbit(sites):
    return min(*rotations(sites), *rotations(mirror(sites[::-1])))


def specimens(n):
    for labels in product(range(3), repeat=n):
        if labels[::-1] in rotations(labels):
            continue
        for signs in product(range(2), repeat=n):
            sites = tuple(2 * x + y for x, y in zip(labels, signs, strict=True))
            text = []
            for k, site in enumerate(sites):
                # Both closure endpoints have odd neighbour permutations.
                end = k == 0 or k == n - 1
                token = "@" * (1 + ((site & 1) ^ end))
                digit = "1" if end else ""
                text.append(f"[C{token}H]{digit}({elements[site // 2]})")
            yield sites, "".join(text)


def graph(sites):
    n = len(sites)
    atoms = "".join(f"C1{n}{elements[x // 2]}00" for x in sites)
    edges = [f"{2*i}-{2*i+1}:0" for i in range(n)]
    edges.extend(f"{2*i}-{2*i+2}:{n}" for i in range(n - 1))
    edges.append(f"0-{2 * n-2}:{n}")
    return atoms, ",".join(sorted(edges))


def count(n):
    # Enumerate constitutional stabilizers directly on position indices.
    total = classes = meso = 0
    for labels in product(range(3), repeat=n):
        if any(all(labels[i] == labels[(j - i) % n] for i in range(n)) for j in range(n)):
            continue
        total += 2**n
        for j in range(n):
            if all(labels[i] == labels[(j + i) % n] for i in range(n)):
                cycles = gcd(n, j)
                classes += 2**cycles
                if (n // cycles) % 2 == 0:
                    meso += 2**cycles
    require(classes % (2 * n) == meso % (2 * n) == 0, "orbit divisibility")
    return dict(records=total, classes=classes // (2 * n), meso=meso // (2 * n))


def parity(sites, order):
    result = ""
    size = 2 * len(sites)
    for k, value in enumerate(sites):
        # Look along implicit H, with the three explicit ligands in
        # predecessor, halogen, successor order. Reorder to atom indices.
        i = 2 * k
        a, b, c = order[(i - 2) % size], order[i + 1], order[(i + 2) % size]
        odd = (a > b) ^ (a > c) ^ (b > c)
        result += ("1" if (value & 1) ^ odd else "2") + "0"
    return result


def check(sites, smiles, data):
    key, atoms, edges, flags, code, mapping, copy, bonds, restored, recoded = data
    order = json.loads(mapping)
    original = list(range(2 * len(sites)))
    require(type(order) is list and all(type(i) is int for i in order), "map type")
    require(sorted(order) == original and key == smiles, "map or order " + smiles)
    require((atoms, edges) == (copy, bonds) == graph(sites), "graph " + smiles)
    require(flags == parity(sites, original), "input parity " + smiles)
    require(restored == parity(sites, order), "decoded parity " + smiles)
    require(bool(code) and code == recoded, "identity " + smiles)
    return code


def controls():
    abc = (0, 2, 4)
    require(next(specimens(3)) == (abc, "[C@@H]1(F)[C@H](Cl)[C@@H]1(Br)"), "ring closure signs")
    require(orbit(abc) == orbit((5, 3, 1)) == orbit((4, 0, 2)), "reversal or rotation")
    require(orbit(abc) != orbit(mirror(abc)), "mirror collapse")
    pair = (0, 2, 4, 1, 3, 5)
    require(orbit(pair) == orbit(mirror(pair)), "meso split")
    fwd, rev = {}, {}
    register(fwd, rev, orbit(abc), "one")
    for sites, code in [((4, 0, 2), "split"), ((1, 2, 4), "one"), ((4, 2, 0), "one")]:
        try:
            register(fwd.copy(), rev.copy(), orbit(sites), code)
        except ValueError:
            continue
        raise ValueError("corrupt partition accepted")
    # Exchanging atoms 1 and 2 reverses only the first center.
    a, b = graph(abc)
    row = ["input", a, b, "202020", "id", "[0,1,2,3,4,5]", a, b, "202020", "id"]
    check(abc, "input", row)
    row[5], row[8] = "[0,2,1,3,4,5]", "102020"
    check(abc, "input", row)
    for index, corrupt in enumerate(
        ["other", "", "", "101010", "", "[0,0,2,3,4,5]", "", "", "202020", "other"]
    ):
        changed = row.copy()
        changed[index] = corrupt
        try:
            check(abc, "input", changed)
        except ValueError:
            continue
        raise ValueError("corrupt stereo record accepted")
    return 13


def bound():
    return dict(binding(), probe=sha(probe), generator=sha(__file__))


def main(limit, rdkit):
    folder = local / f"stereo-rings-{limit}"
    folder.mkdir(exist_ok=True)
    summary = folder / "summary.json"
    summary.unlink(missing_ok=True)
    start = bound()
    rejected = controls()
    sizes = range(3, limit + 1)
    raw = folder / "input.smi"
    with raw.open("w") as out:
        for n in sizes:
            for _, s in specimens(n):
                print(s, file=out)
    for name in ["first", "repeat"]:
        with raw.open() as src, (folder / (name + ".tsv")).open("w") as dst:
            run(
                "java",
                "-Xmx512m",
                "-cp",
                jar,
                probe,
                stdin=src,
                stdout=dst,
                timeout=600,
            )
    capture = sha(folder / "first.tsv")
    require(capture == sha(folder / "repeat.tsv"), "replay drift")
    if rdkit:
        from rdkit import Chem, rdBase

        require(rdBase.rdkitVersion == "2025.09.3", rdBase.rdkitVersion)
    totals = {}
    codes, inverse, smiles, reverse = {}, {}, {}, {}
    with (folder / "first.tsv").open() as rows, raw.open() as source:
        for n in sizes:
            prior = len(codes)
            records = 0
            for sites, s in specimens(n):
                records += 1
                require(next(source) == s + "\n", "input drift")
                code = check(sites, s, next(rows).rstrip("\n").split("\t"))
                label = orbit(sites)
                register(codes, inverse, label, code)
                if rdkit:
                    mol = Chem.MolFromSmiles(s)
                    require(mol is not None, s)
                    register(smiles, reverse, label, Chem.MolToSmiles(mol))
            meso = sum(orbit(mirror(x)) == x for x in codes if len(x) == n)
            totals[n] = dict(records=records, classes=len(codes) - prior, meso=meso)
            require(totals[n] == count(n), f"orbit counts at size {n}")
            print(n, totals[n], flush=True)
        require(next(rows, None) is None and next(source, None) is None, "extra rows")
    require(bound() == start, "changed inputs")
    write(
        summary,
        dict(
            **start,
            controls=rejected,
            inputs=sha(raw),
            capture=capture,
            bySize=totals,
            rdkit=rdBase.rdkitVersion if rdkit else None,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-sites", type=int, choices=range(3, 9), default=5)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    main(args.max_sites, args.rdkit)
