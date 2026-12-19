"""Compare MMFF94 charges with RDKit on fixed, atom-ordered inputs."""

import os
from copy import deepcopy
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from common import (
    local,
    lock,
    java,
    jar,
    pilot,
    sha,
    read,
    write,
    require,
    output,
    loads,
)


def compare(smiles, row):
    label, order, types, formal, partial = row
    require(label == smiles, "input order")
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    p = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
    require(p is not None, smiles)
    ids = range(m.GetNumAtoms())
    expected = [
        [
            a.GetAtomicNum(),
            a.GetNeighbors()[0].GetIdx() if a.GetAtomicNum() == 1 else -1,
        ]
        for a in m.GetAtoms()
    ]
    require(order == expected, "atomic numbers or H parents " + smiles)
    require(types == [p.GetMMFFAtomType(i) for i in ids], "types " + smiles)
    require(
        formal == [p.GetMMFFFormalCharge(i) for i in ids], "formal charges " + smiles
    )
    errors = [
        abs(q - p.GetMMFFPartialCharge(i)) for i, q in zip(ids, partial, strict=True)
    ]
    require(all(x <= 1e-12 for x in errors), "partial charges " + smiles)
    return dict(smiles=smiles, atoms=len(ids), maxAbsoluteError=max(errors))


def main():
    build = read(local / "build.json")
    require(build["jar"] == sha(jar) and build["inputs"]["pin"] == lock, "rebuild")
    require(rdBase.rdkitVersion == "2025.09.3", "RDKit version")
    path = "validation/force/types.json"
    cases = [e["smiles"] for e in read(path)["cases"]] + [
        "[nH+]1ccccc1",
        "C[n+]1ccccc1",
        "Nc1cccc[nH+]1",
    ]
    require(len(cases) == len(set(cases)) == 8, "case set")
    cmd = java("ParameterTest", *cases)
    cp = cmd.index("-cp") + 1
    cmd[cp] = str(pilot / "target/test-classes") + os.pathsep + cmd[cp]
    raw = output(*cmd, timeout=60)
    require(raw == output(*cmd, timeout=60), "MMFF94 replay")
    rows = list(map(loads, raw.splitlines()))
    capture = local / "charges-java.json"
    write(capture, rows)
    results = [compare(s, row) for s, row in zip(cases, rows, strict=True)]
    damaged = deepcopy(rows[0])
    damaged[-1][1] += 0.01
    damaged[-1][2] -= 0.01
    try:
        compare(cases[0], damaged)
    except ValueError as e:
        require(str(e) == "partial charges O", "wrong control failure")
    else:
        raise AssertionError("undetected charge redistribution")
    atoms = sum(x["atoms"] for x in results)
    write(
        local / "charges.json",
        dict(
            pin=lock["sha"],
            jar=sha(jar),
            rdkit=rdBase.rdkitVersion,
            inputs=sha(path),
            capture=sha(capture),
            atoms=atoms,
            results=results,
            status="provisional",
        ),
    )
    print(len(cases), "MMFF94 comparisons", atoms, "atoms")


if __name__ == "__main__":
    main()
