"""Check all dihedral maps independently of Java's rankings or coordinates."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sys

import rdkit
from rdkit import Chem


def require(test, reason):
    if not test:
        raise ValueError(reason)


def smiles(s):
    tags = [
        "[C" + ("@" if (v == "1") ^ (i in (0, len(s) - 1)) else "@@") + "H]"
        for i, v in enumerate(s)
    ]
    return "F" + tags[0] + "1" + "".join(el + "(F)" for el in tags[1:-1]) + tags[-1] + "1F"


def sequence():
    for n in range(3, 13):
        for w in range(1 << n):
            yield format(w, f"0{n}b")[::-1]


def flip(s):
    return s.translate(str.maketrans("01", "10"))


def orbit(s):
    return {u[i:] + u[:i] for u in [s, flip(s[::-1])] for i in range(len(s))}


def inspect(path):
    data = path.read_bytes()
    rows = dict(
        zip(sequence(), (l.split("\t") for l in data.decode("ascii").splitlines()), strict=True)
    )
    tally = Counter()
    flags = Counter()
    groups = {}
    for word, row in rows.items():
        s, flag, real, raw, before, read, code, again, export, reparsed, explicit = row
        n = len(word)
        require(s == smiles(word), "input")
        direct = orbit(word)
        inverse = orbit(flip(word))
        achiral = word in inverse
        tally["inputs"] += 1
        tally["chiral"] += int(not achiral)
        require((code == rows[flip(word)][6]) == achiral, "mirror relation")
        key = min(direct)
        require(groups.setdefault(code, key) == key, "merged")
        require(code == rows[key][6], "split")
        mol = Chem.MolFromSmiles(s)
        mirror = Chem.MolFromSmiles(rows[flip(word)][0])
        out = Chem.MolFromSmiles(export)
        maps = mol.GetSubstructMatches(mirror, uniquify=False, useChirality=False)
        require(len(maps) == 2 * n and out.GetNumAtoms() == mol.GetNumAtoms() == 2 * n, "graph")
        require(mol.HasSubstructMatch(mirror, useChirality=True) == achiral, "external mirror")
        require(out.HasSubstructMatch(mol, useChirality=True) == (code == reparsed), "export")
        require(
            flag in ("65536", "262144") and int(real) == (0 if flag == "65536" else n), "centres"
        )
        require(not achiral or flag == "65536", "achiral")
        flags[n, not achiral, flag] += 1
        tally["incorrectFlag"] += int(not achiral and flag == "65536")
        for name, value in [("inputParity", raw), ("idParity", before), ("decodedParity", read)]:
            require(value in direct | inverse, "other configuration")
            tally[name] += int(value not in direct)
        for name, value in [("idRoundTrip", again), ("smilesRoundTrip", reparsed)]:
            require(value in (code, rows[flip(word)][6]), "unrelated identity")
            tally[name] += int(value != code)
        require((before in direct) == (again == code), "decoded identity")
        require(explicit == (code if n <= 10 else "-"), "explicit hydrogen")
    return rows, dict(
        counts=dict(tally),
        classes=len(groups),
        flags=[[*k, v] for k, v in sorted(flags.items())],
        sha=sha256(data).hexdigest(),
    )


def audit(parent, fixed):
    old, a = inspect(parent)
    new, b = inspect(fixed)
    changes = Counter()
    for w, x in old.items():
        y = new[w]
        if x[6] != y[6]:
            changes["changed"] += 1
            require(x[6] != x[7], "changed stable identity")
        if w in orbit(flip(w)):
            require(x == y, "changed achiral control")
    require(not any(v for k, v in b["counts"].items() if k not in ("inputs", "chiral")), "residual")
    return dict(
        original=a,
        corrected=b,
        changes=dict(changes),
        rdkit=rdkit.__version__,
        checker=sha256(Path(__file__).read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for w in sequence():
            print(smiles(w))
    else:
        print(json.dumps(audit(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
