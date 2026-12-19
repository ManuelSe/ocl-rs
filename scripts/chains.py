"""Enumerate all single-bond CNO paths, retaining reversed and palindromic inputs."""

import argparse
from itertools import product
from common import Path, local, lock, sha, jar, run, write, require, read

probe = Path("validation/regression/ChainCorpus.java")


def validate(max_size, rdkit):
    require(
        read(local / "build.json")["jar"] == sha(jar)
        and read(local / "build.json")["inputs"]["pin"] == lock,
        "run build-java",
    )
    if rdkit:
        from rdkit import Chem, rdBase

        require(rdBase.rdkitVersion == "2025.09.3", rdBase.rdkitVersion)
    folder = local / f"chains-{max_size}"
    folder.mkdir(exist_ok=True)
    raw = folder / "inputs.smi"
    with raw.open("w") as f:
        for n in range(1, max_size + 1):
            for symbols in product("CNO", repeat=n):
                print("".join(symbols), file=f)

    def capture(name):
        out = folder / name
        with raw.open() as src, out.open("w") as dst:
            run(
                "java",
                "-Xmx512m",
                "-cp",
                jar,
                probe,
                stdin=src,
                stdout=dst,
                timeout=300,
            )
        return sha(out)

    digest = capture("first.tsv")
    require(digest == capture("repeat.tsv"), "unstable Java result")
    identities = {}
    reverse = {}
    cross = {}
    valences = dict(C=4, N=3, O=2)
    count = 0
    with raw.open() as src, (folder / "first.tsv").open() as rows:
        for line, record in zip(src, rows, strict=True):
            s = line.strip()
            name, h, bonds, code = record.rstrip("\n").split("\t")
            expected = "".join(
                str(valences[a] - (i > 0) - (i < len(s) - 1)) for i, a in enumerate(s)
            )
            require(
                name == s and h == expected and int(bonds) == len(s) - 1 and code, s
            )
            key = min(s, s[::-1])
            require(identities.setdefault(key, code) == code, "split " + s)
            require(reverse.setdefault(code, key) == key, "collision " + s)
            if rdkit:
                mol = Chem.MolFromSmiles(s)
                require(
                    mol is not None
                    and "".join(str(a.GetTotalNumHs()) for a in mol.GetAtoms())
                    == expected,
                    "RDKit " + s,
                )
                canonical = Chem.MolToSmiles(mol)
                require(cross.setdefault(canonical, key) == key, "RDKit collision " + s)
            count += 1
    expected = sum((3**n + 3 ** ((n + 1) // 2)) // 2 for n in range(1, max_size + 1))
    require(
        count == sum(3**n for n in range(1, max_size + 1))
        and len(identities) == expected
        and (not rdkit or len(cross) == expected),
        "cardinality",
    )
    result = dict(
        pin=lock["sha"],
        jar=sha(jar),
        probe=sha(probe),
        validator=sha(__file__),
        maxAtoms=max_size,
        inputs=sha(raw),
        javaTSV=digest,
        records=count,
        classes=expected,
        rdkit=rdBase.rdkitVersion if rdkit else None,
    )
    print(result)
    write(folder / "summary.json", result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-atoms", type=int, default=9, choices=range(1, 13))
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    validate(args.max_atoms, args.rdkit)
