"""Challenge the scope of spiro junction comparisons across ligand types."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys
from rdkit import rdBase
from spiro_pairs import ring, require, inchi


def variants():
    for equal in [True, False]:
        for size in range(3, 11):
            for element in ["C", "O", "Cl", "Br"]:
                for ether in [False, True] if size % 2 == 0 else [False]:
                    for x, y, u, v, t, r, c in product(range(2), repeat=7):

                        def arm(a, b, tag, d):
                            value = ring(size, a, b, tag, d)
                            if ether:
                                offset = value.index(")") + 1 + (size - 4) // 2
                                require(value[offset] == "C", "central spacer")
                                value = value[:offset] + "O" + value[offset + 1 :]
                            return value

                        a = arm(x, y, element, "1")
                        b = arm(u, v, element if equal else "F", "2")
                        if r:
                            a, b = b, a
                        text = (
                            "[C" + "@" * (1 + t) + "]" + ("21" if c else "12") + "(" + a + ")" + b
                        )
                        marks = (x + y, u + v)
                        if equal:
                            marks = tuple(sorted(marks))
                        sign = t ^ c ^ r ^ x ^ u if x != y and u != v else -1
                        yield text, (equal, size, element, ether, *marks, sign)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def compare(folder):
    builds = {}
    for name in ["source", "fixed", "combined"]:
        builds[name] = digest(folder / (name + "-ea.tsv"))
        require(builds[name] == digest(folder / (name + "-da.tsv")), "assertions")
    require(builds["fixed"] == builds["combined"], "combined build")
    seen = {k: {} for k in ["pin", "change", "standard"]}
    counts = Counter()
    with (folder / "source-ea.tsv").open() as a, (folder / "fixed-ea.tsv").open() as b:
        for (text, key), old, new in zip(variants(), a, b, strict=True):
            equal, size, element, ether, x, y, sign = key
            meso = equal and (x, y) == (0, 2)
            affected = equal and sign != -1
            left, right = old.rstrip("\n").split("\t"), new.rstrip("\n").split("\t")
            for fields in (left, right):
                require(len(fields) == 11 and fields[0] == text, "input order")
                require(fields[1:4] == fields[4:7] == fields[7:10], "transport")
            require((left[1] != right[1]) == affected, "identifier change")
            require(equal or old == new, "different rings")
            require(right[2:4] == [str(2 if meso else 4), str(4 + (sign != -1))], "classification")
            standard = inchi(text)
            require(("/m" not in standard) == meso, "mirror classification")
            for name, value in [("pin", left[1]), ("change", right[1]), ("standard", standard)]:
                k = key[:-1] + (-1,) if name == "pin" and affected else key
                require(seen[name].setdefault(k, value) == value, "split " + name)
            counts["changedCodes"] += affected
            counts["wrongChiralityBefore"] += (left[2] == "2") != meso
            counts["controls" if not equal else "equivalent"] += 1
    for name, rows in seen.items():
        require(
            len(rows) == len(set(rows.values())) == (768 if name == "pin" else 816), "class counts"
        )
    return dict(
        counts=counts,
        captures=builds,
        classes={k: len(v) for k, v in seen.items()},
        reader=digest(Path(__file__)),
        base=digest(Path(__file__).with_name("spiro_pairs.py")),
        probe=digest(Path("validation/differential/SpiroPairs.java")),
        rdkit=rdBase.rdkitVersion,
    )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for text, _ in variants():
            print(text)
    else:
        print(json.dumps(compare(Path(sys.argv[1])), indent=2, sort_keys=True))
