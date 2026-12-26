"""Check mixed stereo inputs across RDKit, OCL, IDCode and SMILES."""

from collections import Counter
from itertools import product
from subprocess import PIPE

from rdkit import Chem, rdBase
from common import Path, jar, local, lock, read, require, run, sha, write

probe = Path("validation/regression/StereoExchange.java")


def arm(i, n):
    # Priority ranks are fixed by mass, Z before E, then R before S.
    isotope = "13" if i < 4 else ""
    hand = "@@" if i & 1 else "@"
    end = "/F" if i & 2 else "\\F"
    return f"[{isotope}C{hand}H](F)" + "C" * n + "/C=C" + end


def drawings(counts):
    for n, a, b, reverse in product((0, 1, 3, 7), range(8), range(8), (False, True)):
        marker = "@@" if reverse else "@"
        text = f"Br[C{marker}](Cl)({arm(a, n)}){arm(b, n)}"
        molecule = Chem.MolFromSmiles(text)
        require(molecule is not None, "independent parse")
        for item in [*molecule.GetAtoms(), *molecule.GetBonds()]:
            item.ClearProp("_CIPCode")
        Chem.AssignCIPLabels(molecule)
        expected = {3: "RS"[a & 1], 8 + n: "RS"[b & 1]}
        if a != b:
            letter = "S" if (a < b) != reverse else "R"
            expected[1] = letter.lower() if (a ^ b) == 1 else letter
        actual = {
            x.GetIdx(): x.GetProp("_CIPCode")
            for x in molecule.GetAtoms() if x.HasProp("_CIPCode")
        }
        require(actual == expected, "tetrahedral label")
        counts[actual.get(1, "none")] += 1
        for x, i in ((5 + n, a), (10 + 2 * n, b)):
            double = molecule.GetBondBetweenAtoms(x, x + 1)
            require(double.GetProp("_CIPCode") == ("E" if i & 2 else "Z"), "alkene label")
        code = Chem.MolToSmiles(molecule)
        rev = Chem.RenumberAtoms(molecule, list(reversed(range(molecule.GetNumAtoms()))))
        key = (n, b, a) if reverse else (n, a, b)
        for form in (text, code, Chem.MolToSmiles(rev, canonical=False)):
            yield form, key, code


def check(cases, rows):
    identifiers, canonical = {}, {}
    for (src, key, code), row in zip(cases, rows, strict=True):
        original, identity, direct, restored = row.split("\t")
        require(original == src and identity, "missing or misplaced record")
        require(identifiers.setdefault(key, identity) == identity, "IDCode split")
        require(canonical.setdefault(key, code) == code, "canonical SMILES split")
        for output in (direct, restored):
            value = Chem.MolFromSmiles(output)
            require(value is not None and Chem.MolToSmiles(value) == code, "export drift")
    for groups in (identifiers, canonical):
        require(len(groups) == len(set(groups.values())) == 256, "identity collision")


def controls(cases, rows):
    # Substitute fields from another configuration, one at a time.
    i = next(i for i, row in enumerate(cases) if row[1] != cases[0][1])
    index = next(j for j, row in enumerate(cases) if j > i and row[1] == cases[i][1])
    for field in range(4):
        modified = rows.copy()
        fields = modified[index].split("\t")
        fields[field] = rows[0].split("\t")[field]
        modified[index] = "\t".join(fields)
        try:
            check(cases, modified)
        except ValueError:
            continue
        raise ValueError(f"missed exchange in column {field}")


def main():
    build = read(local / "build.json")
    require(build["inputs"]["pin"] == lock and build["jar"] == sha(jar), "run build-java")
    path = local / "stereo-exchange.json"
    path.unlink(missing_ok=True)
    counts = Counter()
    cases = list(drawings(counts))
    require(len(cases) == 1536, "sample size")
    payload = "".join(text + "\n" for text, _, _ in cases).encode("ascii")
    raw = local / "stereo-exchange.txt"
    raw.write_bytes(payload)
    streams = []
    for i in (1, 2):
        result = run("java", "-cp", jar, probe, input=payload, stdout=PIPE, timeout=120)
        rows = result.stdout.decode("ascii").splitlines()
        check(cases, rows)
        controls(cases, rows)
        stream = local / f"stereo-exchange-{i}.tsv"
        stream.write_bytes(result.stdout)
        streams.append(sha(stream))
    require(streams[0] == streams[1] and sha(jar) == build["jar"], "replay drift")
    write(path, dict(
        pin=lock["sha"], jar=sha(jar), rdkit=rdBase.rdkitVersion,
        probe=sha(probe), comparator=sha(__file__), inputs=sha(raw),
        captures=streams, labels=counts, cases=len(cases), identities=256,
        controlsPerPass=4,
    ))
    print(len(cases), "drawings and exports", counts)


if __name__ == "__main__":
    main()
