"""Exact rooted ring partition, derived before reading either toolkit identity."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

import rdkit
from rdkit import Chem


def check(value, message):
    if not value:
        raise ValueError(message)


def reading(s, n, step):
    rows = re.findall(r"\[C(@@?)H\](1?)\((Cl|F)\)", s)
    check(len(rows) == n and "".join(f"[C{t}H]{d}({e})" for t, d, e in rows) == s, "syntax")
    (start,) = [i for i, (_, _, e) in enumerate(rows) if e == "Cl"]
    signs = []
    for i in range(n):
        j = (start + step * i) % n
        tag, closure, _ = rows[j]
        check(bool(closure) == (j in (0, n - 1)), "closure")
        signs.append((tag == "@") ^ bool(closure) ^ (step == -1))
    return tuple(signs)


def register(partition, key, code):
    check(partition.setdefault(code, key) == key, "merged")
    check(partition.setdefault(key, code) == code, "split")


def inspect(path):
    lines = path.read_bytes()
    records = iter(lines.decode("ascii").splitlines())
    results = []
    for n in range(3, 13):
        java = {}
        external = {}
        meso = Counter()
        for word in range(2**n):
            signs = tuple(map(int, format(word, f"0{n}b")[::-1]))
            reflected = signs[:1] + signs[:0:-1]
            key = min(signs, tuple(1 - x for x in reflected))
            symmetric = reflected == signs
            expected = "131073" if symmetric else "262144"
            row = next(records, "").split("\t")
            check(len(row) == 12 and row[:2] == [str(n), str(word)], "order")
            check(row[2] == row[4] == row[7] == row[10] == expected, "chirality")
            check(row[3] == row[5] == row[8] == row[11] and row[3], "identity")
            register(java, key, row[3])
            for s, step in [(row[6], 1), (row[9], -1)]:
                check(reading(s, n, step) == signs, "orientation")
                m = Chem.MolFromSmiles(s)
                check(m is not None and m.GetNumAtoms() == 2 * n, "RDKit parse")
                register(external, key, Chem.MolToSmiles(m, isomericSmiles=True))
            if symmetric:
                meso[key] += 1
        check(len(java) == len(external) == 2**n, "size")
        check(len(meso) == 1 << (n // 2) and set(meso.values()) == {2}, "meso count")
        results.append(dict(n=n, words=2**n, classes=len(java) // 2, meso=len(meso)))
    check(next(records, None) is None, "extra")
    return dict(
        rdkit=rdkit.__version__,
        rows=results,
        checker=sha256(Path(__file__).read_bytes()).hexdigest(),
        capture=sha256(lines).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(inspect(Path(sys.argv[1])), sort_keys=True, indent=2))
