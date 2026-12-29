"""Compare omitted and assigned middle stereochemistry by completion sets."""

import argparse
import json
from itertools import islice

from common import jar, local, require, run, sha, write
from odd_chains import bound, check, parity, probe, redundant
from ring_corpus import register
from stereo_chains import graph, halogens, orbit, specimens


def cases(limit):
    for n in range(1, limit + 1, 2):
        mid = n // 2
        for sites, smiles in specimens(n):
            if sites[mid] % 2:
                continue
            left, right = sites[:mid], sites[mid + 1:]
            prefix = "C" + "".join(
                "[C" + "@" * (1 + i % 2) + "H](" + halogens[i // 2] + ")" for i in left
            )
            require(smiles.startswith(prefix + "[C@H]"), "unexpected center token")
            tail = smiles[len(prefix) + 5:]
            flipped = left + (sites[mid] + 1,) + right
            yield sites, flipped, (smiles, prefix + "[C@@H]" + tail, prefix + "C" + tail)


def unknown(sites, smiles, row, assigned):
    if redundant(sites):
        code = check(sites, smiles, row)
        require(code == assigned, "erasing a redundant tag changed identity")
        return code
    key, atoms, edges, signs, flags, kind, code, mapping, copy, bonds, restored, centers, label, again = row
    order = json.loads(mapping)
    original = list(range(2 * len(sites) + 2))
    require(type(order) is list and all(type(i) is int for i in order), "map type")
    require(sorted(order) == original and key == smiles, "map or order " + smiles)
    require((atoms, edges) == (copy, bonds) == graph(sites), "graph " + smiles)
    for observed, indices in [(signs, original), (restored, order)]:
        expected = parity(sites, indices)
        mid = len(sites)
        require(observed == expected[:mid] + "3" + expected[mid + 1:], "parity " + smiles)
    require(flags == centers == "01" * len(sites) + "00", "center flags " + smiles)
    require(kind == label == "0", "unknown chirality " + smiles)
    require(bool(code) and code == again and code != assigned, "erasure identity " + smiles)
    return code


def controls(first):
    # First three-site example has opposite-handed arms and an omitted middle tag.
    with first.open() as rows:
        sample = list(islice(rows, 12))
    a, _, strings = next(islice(cases(3), 3, None))
    row = sample[-1].rstrip("\n").split("\t")
    assigned = sample[-3].split("\t")[6]
    unknown(a, strings[2], row, assigned)
    for i in range(14):
        changed = row.copy()
        changed[i] = "[]" if i == 7 else row[i] + "!"
        try:
            unknown(a, strings[2], changed, assigned)
        except ValueError:
            continue
        raise ValueError(f"accepted changed field {i}")
    for i in (3, 10):
        for value in "012":
            changed = row.copy()
            changed[i] = changed[i][:3] + value + changed[i][4:]
            try:
                unknown(a, strings[2], changed, assigned)
            except ValueError:
                continue
            raise ValueError("accepted loss or assignment of unknown parity")
    return 20


def analyze(rows, limit, chem=None):
    codes, inverse, other, back = {}, {}, {}, {}
    counts = {}
    for a, b, strings in cases(limit):
        x, y, z = [next(rows).rstrip("\n").split("\t") for _ in strings]
        first = check(a, strings[0], x)
        second = check(b, strings[1], y)
        erased = unknown(a, strings[2], z, first)
        one, two = frozenset([orbit(a)]), frozenset([orbit(b)])
        for key, s, code in zip((one, two, one | two), strings, (first, second, erased)):
            register(codes, inverse, key, code)
            if chem:
                mol = chem.MolFromSmiles(s)
                require(mol is not None, s)
                register(other, back, key, chem.MolToSmiles(mol))
        tally = counts.setdefault(len(a), dict(redundant=0, distinct=0))
        tally["redundant" if one == two else "distinct"] += 1
    require(next(rows, None) is None, "extra observations")
    for n, tally in counts.items():
        fixed = 3 * 6 ** (n // 2)
        require(tally == dict(redundant=fixed, distinct=6**n // 2 - fixed), "counts")
    require(len(codes) == sum(6**n // 2 + t["distinct"] // 2 for n, t in counts.items()),
            "wrong number of identities")
    return dict(bySize=counts, identities=len(codes))


def main(limit, rdkit):
    folder = local / f"unknown-centers-{limit}"
    folder.mkdir(exist_ok=True)
    summary = folder / "summary.json"
    summary.unlink(missing_ok=True)
    start = bound()
    raw = folder / "input.smi"
    with raw.open("w") as out:
        for _, _, strings in cases(limit):
            print(*strings, sep="\n", file=out)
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
    results["controls"] = controls(first) if limit >= 3 else 0
    print(results)
    write(summary, dict(**start, **results, checker=sha(__file__), inputs=sha(raw),
                        capture=sha(first), rdkit=version))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-sites", type=int, choices=[1, 3, 5, 7], default=5)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    main(args.max_sites, args.rdkit)
