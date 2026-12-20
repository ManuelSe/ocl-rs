"""Test constitutional identity under the dihedral group of a single cycle."""

import argparse
import itertools
import math
from common import Path, local, lock, jar, sha, run, read, write, require

probe = Path("validation/regression/RingCorpus.java")
tokens = ("C", "N", "O", "C(C)", "N(C)")
valence = {"C": 4, "N": 3, "O": 2}


def inputs(limit):
    for n in range(3, limit + 1):
        for word in itertools.product(tokens, repeat=n):
            smiles = word[0][0] + "1" + word[0][1:] + "".join(word[1:]) + "1"
            yield word, smiles


def orbit(word):
    return min(s[i:] + s[:i] for s in (word, word[::-1]) for i in range(len(s)))


def count(n):
    # Each permutation fixes q^cycles assignments of q colors.
    q = len(tokens)
    rotations = sum(q ** math.gcd(i, n) for i in range(n))
    if n % 2:
        reflections = n * q ** ((n + 1) // 2)
    else:
        reflections = (n // 2) * (q ** (n // 2) + q ** (n // 2 + 1))
    return (rotations + reflections) // (2 * n)


def graph(word):
    n = len(word)
    atoms = []
    edges = []
    ring = []
    for site in word:
        a = len(atoms)
        ring.append(a)
        branched = len(site) > 1
        element = site[0]
        atoms.append(f"{element}{valence[element]-2-branched}{n}")
        if branched:
            atoms.append("C30")
            edges.append(f"{a}-{a+1}:0")
    for a, b in zip(ring, ring[1:] + ring[:1], strict=True):
        edges.append(f"{min(a,b)}-{max(a,b)}:{n}")
    return "".join(atoms), ",".join(sorted(edges))


def check_record(word, smiles, record):
    key, atoms, bonds, code = record.rstrip("\n").split("\t")
    require(key == smiles and (atoms, bonds) == graph(word) and bool(code), smiles)
    return code


def register(by_word, by_code, word, code):
    require(by_word.setdefault(word, code) == code, "split identity " + str(word))
    require(by_code.setdefault(code, word) == word, "collision " + str(word))


def controls():
    word = ("C(C)", "O", "N")
    good = "C1(C)ON1\tC13C30O03N13\t0-1:0,0-2:3,0-3:3,2-3:3\tplaceholder"
    check_record(word, "C1(C)ON1", good)
    a, b = {}, {}
    register(a, b, orbit(word), "x")
    register(a, b, orbit(word[::-1]), "x")
    failures = 0
    for f, args in [
        *(
            (check_record, (word, "C1(C)ON1", good.replace(x, y)))
            for x, y in [
                ("C1(C)", "N1(C)"),
                ("C13", "C23"),
                ("O03", "O00"),
                ("2-3:3", "1-3:3"),
                ("placeholder", ""),
            ]
        ),
        (register, (a.copy(), b.copy(), orbit(word), "y")),
        (register, (a.copy(), b.copy(), ("C", "O", "N"), "x")),
    ]:
        try:
            f(*args)
        except ValueError:
            failures += 1
        else:
            raise ValueError("negative control accepted")
    return failures


def binding():
    build = read(local / "build.json")
    require(
        build["jar"] == sha(jar) and build["inputs"]["pin"] == lock, "run build-java"
    )
    return dict(
        pin=lock["sha"],
        jar=sha(jar),
        probe=sha(probe),
        comparator=sha(__file__),
        common=sha("scripts/common.py"),
    )


def validate(limit, rdkit):
    folder = local / f"rings-{limit}"
    folder.mkdir(exist_ok=True)
    summary = folder / "summary.json"
    summary.unlink(missing_ok=True)
    bound = binding()
    negative = controls()
    raw = folder / "inputs.smi"
    with raw.open("w") as dst:
        for _, s in inputs(limit):
            print(s, file=dst)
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
    require(capture == sha(folder / "repeat.tsv"), "Java replay drift")
    if rdkit:
        from rdkit import Chem, rdBase

        require(rdBase.rdkitVersion == "2025.09.3", rdBase.rdkitVersion)
    entries = {}
    checked = 0
    by_word, by_code = {}, {}
    cross, reverse = {}, {}
    with (folder / "first.tsv").open() as rows, raw.open() as lines:
        for (word, s), rawline, record in zip(inputs(limit), lines, rows, strict=True):
            require(rawline == s + "\n", "input drift")
            code = check_record(word, s, record)
            key = orbit(word)
            register(by_word, by_code, key, code)
            if rdkit:
                mol = Chem.MolFromSmiles(s)
                require(mol is not None, s)
                canonical = Chem.MolToSmiles(mol)
                register(cross, reverse, key, canonical)
            checked += 1
            n = len(word)
            if word == (tokens[-1],) * n:
                total = count(n)
                entries[n] = dict(inputs=len(tokens) ** n, classes=total)
                require(
                    len(by_word) == sum(e["classes"] for e in entries.values()),
                    "orbit count",
                )
                print(n, total, checked, flush=True)
    require(binding() == bound, "inputs changed")
    write(
        summary,
        dict(
            **bound,
            limit=limit,
            records=checked,
            classes=len(by_code),
            bySize=entries,
            inputs=sha(raw),
            capture=capture,
            controls=negative,
            rdkit=rdBase.rdkitVersion if rdkit else None,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-size", type=int, choices=range(3, 9), default=6)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    validate(args.max_size, args.rdkit)
