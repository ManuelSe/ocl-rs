"""Ternary configuration markers on even chains, including mixed missing sites."""

import argparse
import json
from itertools import product
from math import comb

from common import jar, local, require, run, sha, write
from odd_chains import bound, parity, probe
from ring_corpus import register
from stereo_chains import graph, halogens

# Two oriented, one unspecified alternative per element.
tokens = tuple(atom + "(" + x + ")" for x in halogens for atom in ("[C@H]", "[C@@H]", "C"))


def reverse(word):
    return tuple(i if i % 3 == 2 else i + 1 - 2 * (i % 3) for i in reversed(word))


def cases(n):
    for word in product(range(9), repeat=n):
        yield word, "C" + "".join(tokens[i] for i in word) + "C"


def expected_classes(n, missing):
    # A fixed word under reversal has a mirrored mask. One half specifies both.
    total = comb(n, missing) * 3**missing * 6**(n - missing)
    h = missing // 2
    fixed = 0 if missing % 2 else comb(n // 2, h) * 3**h * 6**(n // 2 - h)
    return (total + fixed) // 2


def check(word, smiles, row):
    key, atoms, edges, signs, flags, kind, code, mapping, copy, bonds, restored, centers, label, again = row
    n = len(word)
    order = json.loads(mapping)
    original = list(range(2 * n + 2))
    require(type(order) is list and all(type(i) is int for i in order), "map type")
    require(sorted(order) == original and key == smiles, "map or order " + smiles)
    # Preserve element and use a placeholder orientation only at omitted sites.
    sites = tuple(2 * (i // 3) + int(i % 3 == 1) for i in word)
    require((atoms, edges) == (copy, bonds) == graph(sites), "graph " + smiles)
    missing = [2 * j + 1 for j, i in enumerate(word) if i % 3 == 2]
    for observed, indices in [(signs, original), (restored, order)]:
        expected = list(parity(sites, indices))
        for pos in missing:
            expected[pos] = "3"
        require(observed == "".join(expected), "parity " + smiles)
    require(flags == centers == "01" * n + "00", "center flags " + smiles)
    category = 0 if missing else 2 if word == word[::-1] else 4
    require(kind == label == str(category << 16), "chirality " + smiles)
    require(bool(code) and code == again, "identity " + smiles)
    return code, len(missing)


def analyze(stream, limit, chem):
    codes, inverse, other, back = {}, {}, {}, {}
    results = {}
    for n in range(2, limit + 1, 2):
        counts = [0] * (n + 1)
        for word, smiles in cases(n):
            code, missing = check(word, smiles, next(stream).rstrip("\n").split("\t"))
            orbit = min(word, reverse(word))
            counts[missing] += int(orbit not in codes)
            register(codes, inverse, orbit, code)
            if chem:
                mol = chem.MolFromSmiles(smiles)
                require(mol is not None, smiles)
                register(other, back, orbit, chem.MolToSmiles(mol))
        require(counts == [expected_classes(n, m) for m in range(n + 1)], "mask count")
        results[n] = counts
    require(next(stream, None) is None, "extra observations")
    return results


def controls(path):
    # F and Cl keep the two positions chemically distinct.
    probes = {(0, 5), (0, 3), (0, 4), (2, 3), (2, 5), (5, 1)}
    records = {}
    with path.open() as rows:
        for word, smiles in cases(2):
            row = next(rows).rstrip("\n").split("\t")
            if word in probes:
                records[word] = (smiles, row)
    target = (0, 5)
    smiles, row = records[target]
    require(reverse(target) == (5, 1), "invert assigned, retain unknown")
    require(records[5, 1][1][6] == row[6], "reversed partial")
    failures = 0
    for wrong in [(0, 3), (0, 4), (2, 3), (2, 5)]:
        # Assign either configuration, switch the known site or lose it.
        bad = records[wrong][1].copy()
        bad[0] = smiles
        try:
            check(target, smiles, bad)
        except ValueError:
            failures += 1
    require(failures == 4, "accepted a misplaced or changed assignment")
    return failures


def main(limit, rdkit):
    folder = local / f"partial-chains-{limit}"
    folder.mkdir(exist_ok=True)
    summary = folder / "summary.json"
    summary.unlink(missing_ok=True)
    start = bound()
    raw = folder / "input.smi"
    with raw.open("w") as out:
        for n in range(2, limit + 1, 2):
            for _, smiles in cases(n):
                print(smiles, file=out)
    first = folder / "first.tsv"
    repeat = folder / "repeat.tsv"
    for dst in (first, repeat):
        with raw.open() as source, dst.open("w") as result:
            run("java", "-Xmx512m", "-cp", jar, probe, stdin=source, stdout=result, timeout=900)
    require(sha(first) == sha(repeat), "capture drift")
    chem = version = None
    if rdkit:
        from rdkit import Chem, rdBase
        chem, version = Chem, rdBase.rdkitVersion
        require(version == "2025.09.3", version)
    with first.open() as rows:
        results = analyze(rows, limit, chem)
    require(start == bound(), "changed inputs")
    results_controls = controls(first)
    print(results)
    write(summary, dict(**start, controls=results_controls, byMissing=results, checker=sha(__file__), inputs=sha(raw),
                        capture=sha(first), rdkit=version))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-sites", type=int, choices=[2, 4, 6], default=4)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    main(args.max_sites, args.rdkit)
