"""Predict two-ring exchanges and compare with InChI and the Java transports."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

from rdkit import Chem, rdBase
from rdkit.Chem import rdinchi


def require(ok, message):
    if not ok:
        raise ValueError(message)


def ring(size, x, y, element, digit):
    def site(sign):
        return "[C" + "@" * (sign + 1) + "H]"

    return site(x) + "(" + element + ")" + "C" * (size - 3) + site(y) + digit + element


def panel(equal):
    for a, b in product(range(3, 11), repeat=2):
        if equal and a != b:
            continue
        for x, y, u, v, t, r, c in product(range(2), repeat=7):
            f = ring(a, x, y, "F", "1")
            second = ring(b, u, v, "F" if equal else "Cl", "2")
            first, last = (second, f) if r else (f, second)
            text = "[C" + "@" * (1 + t) + "]" + ("21" if c else "12") + "(" + first + ")" + last
            distinct = x != y and u != v
            marks = (x + y, u + v)
            if equal:
                marks = tuple(sorted(marks))
            key = (a, b, *marks, t ^ c ^ r ^ x ^ u if distinct else -1)
            yield text, key, r


def inchi(text):
    # Keep the original junction tag until InChI has consumed it.
    m = Chem.MolFromSmiles(text, sanitize=False)
    Chem.SanitizeMol(m)
    value, status, msg, *_ = rdinchi.MolToInchi(m)
    require(status == 0 and value.startswith("InChI=1S/"), msg)
    return value


def check_row(row, smiles, kind, centers):
    fields = row.rstrip("\n").split("\t")
    require(len(fields) == 11 and fields[0] == smiles, "observation order")
    for i in (1, 4, 7):
        require(fields[i] == fields[1], "identity changed on transport")
        require(fields[i + 1 : i + 3] == [str(kind), str(centers)], "chirality or center count")
    return fields[1]


def compare(equal, before, after):
    canonical = {}
    pinned = {}
    fixed = {}
    omitted = defaultdict(set)
    counts = Counter()
    with before.open() as a, after.open() as b:
        for (text, key, r), old, new in zip(panel(equal), a, b, strict=True):
            size, _, x, y, sign = key
            meso = equal and (x, y) == (0, 2)
            junction = sign != -1
            value = inchi(text)
            require(("/m" not in value) == meso, "InChI mirror")
            require(canonical.setdefault(key, value) == value, "InChI split")
            was_meso = equal and size == 3 and (meso or junction)
            old_id = check_row(old, text, 2 if was_meso else 4, 4 + (junction and not equal))
            new_id = check_row(new, text, 2 if meso else 4, 4 + junction)
            original = key[:-1] + (-1,) if equal and junction else key
            require(pinned.setdefault(original, old_id) == old_id, "pin split")
            require(fixed.setdefault(key, new_id) == new_id, "candidate split")
            require((old_id != new_id) == (equal and junction), "unexpected ID change")
            if not equal:
                require(old == new, "mixed control changed")
            omitted[key[:-1] + (sign ^ r if junction else -1,)].add(value)
            counts["drawings"] += 1
            counts["wrongChiralityBefore"] += meso != was_meso
            counts["missingCentersBefore"] += equal and junction
    for mapping in (canonical, pinned, fixed):
        require(len(mapping) == len(set(mapping.values())), "merged keys")
    require(len(fixed) == (56 if equal else 640), "class inventory")
    splits = sum(len(v) > 1 for v in omitted.values())
    require(splits == (16 if equal else 128), "omitted branch swap")
    return dict(
        counts,
        classes=len(fixed),
        pinClasses=len(pinned),
        negativeSplits=splits,
        before=sha256(before.read_bytes()).hexdigest(),
        after=sha256(after.read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    if len(sys.argv) == 2:
        require(sys.argv[1] in ("equal", "pairs"), "panel")
        for s, _, _ in panel(sys.argv[1] == "equal"):
            print(s)
    else:
        before, after = map(Path, sys.argv[1:])
        result = {
            k: compare(k == "equal", before / (k + ".tsv"), after / (k + ".tsv"))
            for k in ("equal", "pairs")
        }
        result.update(
            rdkit=rdBase.rdkitVersion, reader=sha256(Path(__file__).read_bytes()).hexdigest()
        )
        print(json.dumps(result, indent=2, sort_keys=True))
