"""Exact partitions and center flags for chains with a unique middle site."""

import argparse
import json

import stereo_chains
from common import Path, local, jar, require, run, sha, write
from ring_corpus import binding, register
from stereo_chains import specimens, mirror, orbit, graph

probe = Path(__file__).resolve().parents[1] / "validation/regression/OddChains.java"


def redundant(sites):
    center = len(sites) // 2
    return sites[:center] == mirror(sites[center + 1:][::-1])


def parity(sites, order):
    result = ["0"] * len(order)
    for k, value in enumerate(sites):
        if k == len(sites) // 2 and redundant(sites):
            continue
        i = 2 * k + 1
        a = order[i - 2 if k else 0]
        b, c = order[i + 1], order[i + 2]
        odd = (a > b) ^ (a > c) ^ (b > c)
        result[i] = "1" if (value & 1) ^ odd else "2"
    return "".join(result)


def check(sites, smiles, row):
    key, atoms, edges, signs, flags, kind, code, mapping, copy, bonds, restored, centers, label, again = row
    order = json.loads(mapping)
    original = list(range(2 * len(sites) + 2))
    require(type(order) is list and all(type(i) is int for i in order), "map type")
    require(sorted(order) == original and key == smiles, "map or order " + smiles)
    require((atoms, edges) == (copy, bonds) == graph(sites), "graph " + smiles)
    require(signs == parity(sites, original), "input parity " + smiles)
    require(restored == parity(sites, order), "decoded parity " + smiles)
    require(flags == centers == signs.replace("2", "1"), "stereo flags " + smiles)
    category = 1 if len(sites) == 1 else 2 if sites == sites[::-1] else 4
    require(kind == label == str(category << 16), "chirality " + smiles)
    require(bool(code) and code == again, "identity " + smiles)
    return code


def controls():
    require(next(specimens(3)) == ((0, 0, 0), "C[C@H](F)[C@H](F)[C@H](F)C"), "literal")
    require(orbit((0, 0, 1)) == orbit((0, 1, 1)), "identical arms")
    require(orbit((0, 0, 0)) != orbit((0, 1, 0)), "mirror arms")
    require(orbit((0, 0, 2)) == orbit((3, 1, 1)), "reversal")
    sites = (0, 0, 1)
    a, b = graph(sites)
    row = ["test", a, b, "02000100", "01000100", "262144", "id",
           "[0,2,1,3,4,5,6,7]", a, b, "02000100", "01000100", "262144", "id"]
    check(sites, "test", row)
    # Swap the first two ligands of the first center.
    row[7], row[10] = "[2,1,0,3,4,5,6,7]", "01000100"
    check(sites, "test", row)
    changes = ["wrong", "", "", "02020100", "01010100", "131072", "",
               "[0,0,2,3,4,5,6,7]", "", "", "02000100", "01010100", "131072", "other"]
    for i, bad in enumerate(changes):
        altered = row.copy()
        altered[i] = bad
        try:
            check(sites, "test", altered)
        except ValueError:
            continue
        raise ValueError("corrupt field accepted " + str(i))
    return len(changes) + stereo_chains.controls()


def bound():
    return dict(binding(), probe=sha(probe), generator=sha(__file__), chain=sha(stereo_chains.__file__))


def main(limit, rdkit):
    folder = local / f"stereo-odd-{limit}"
    folder.mkdir(exist_ok=True)
    summary = folder / "summary.json"
    summary.unlink(missing_ok=True)
    start = bound()
    rejected = controls()
    sizes = range(1, limit + 1, 2)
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
            achiral = sum(orbit(mirror(x)) == x for x in codes if len(x) == n)
            ignored = sum(redundant(x) for x in codes if len(x) == n)
            totals[n] = dict(records=records, classes=len(codes) - prior, achiral=achiral, redundant=ignored)
            require(records == 6**n == 2 * (len(codes) - prior), "class count")
            require(achiral == ignored == 3 * 6**(n // 2), "mirror and redundancy counts")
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
    parser.add_argument("--max-sites", type=int, choices=[1, 3, 5, 7], default=5)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    main(args.max_sites, args.rdkit)
