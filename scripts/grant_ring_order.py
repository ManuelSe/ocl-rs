"""Resolve two unmapped-neighbour ties before the ordinary order audit."""

import json
from pathlib import Path
import sys
from rdkit import Chem, rdBase
import grant_order
from grant_stereo import require, sha, sort_parity

TARGETS = {"114330": 20, "710014": 23}


def context(text, site):
    mol = Chem.MolFromSmiles(text.split(">")[0], sanitize=False)
    require(mol is not None, "parse")
    (atom,) = [a for a in mol.GetAtoms() if a.GetAtomMapNum() == site]
    require(atom.GetSymbol() == "C" and atom.GetNumExplicitHs() == 1, "site")

    def shell(a):
        around = ".".join(sorted(b.GetSymbol() for b in a.GetNeighbors()))
        return f"{a.GetAtomMapNum()}:{a.GetSymbol()}:{around}"

    order = [shell(a) for a in atom.GetNeighbors()]
    require(len(order) == len(set(order)) == 3, "ambiguous environment")
    tag = atom.GetChiralTag()
    require(
        tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW),
        "chirality",
    )
    return order, 1 if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW else 2


def resolve(fields, details, expected):
    order, ref = expected
    p, *observed = details
    require(sorted(order) == sorted(observed), "environment")
    require(fields[1:4] == ["C", p, "1"] and p in ("1", "2"), "observation")
    require(fields[4:] == [s.split(":")[0] for s in observed], "map order")

    # Negative labels are local to this comparison. Keep every original nonzero map.
    def ids(labels):
        return [int(x.split(":")[0]) or -1 - order.index(x) for x in labels]

    require(sort_parity(ids(order), ref) == sort_parity(ids(observed), int(p)), "configuration")
    return fields[:4] + list(map(str, ids(observed)))


def adjusted(path, detail, expected):
    with detail.open() as f:
        items = {}
        for line in f:
            key, site, *parts = line.rstrip().split("\t")
            require(TARGETS[key] == int(site) and key not in items, "key")
            items[key] = parts
    require(items.keys() == TARGETS.keys(), "supplement")
    with path.open() as stream:
        for line in stream:
            key = line.split("\t", 1)[0]
            if key not in TARGETS:
                yield line
                continue
            row = line.rstrip("\n").split("\t")
            entries = row[3].split(",")
            (i,) = [i for i, x in enumerate(entries) if int(x.split(":")[0]) == TARGETS[key]]
            entries[i] = ":".join(resolve(entries[i].split(":"), items.pop(key), expected[key]))
            row[3] = ",".join(entries)
            yield "\t".join(row) + "\n"
    require(not items, "missing row")


def audit(root):
    require(rdBase.rdkitVersion == "2025.09.3", "version")
    raw = root / "out"
    s = raw / "summary.json"
    report = json.loads(s.read_text())
    inputs = root / "data/inputs.tsv"
    require(sha(inputs) == report["selection"]["inputs"], "selection")
    with inputs.open() as lines:
        expected = {
            key: context(text, TARGETS[key])
            for key, text in (line.rstrip("\n").split("\t") for line in lines)
            if key in TARGETS
        }
    require(expected.keys() == TARGETS.keys(), "selection rows")
    hashes = {}
    results = []
    for suffix in ("ea", "da"):
        streams = {}
        for build in ("pin", "master", "combined"):
            source = raw / f"{build}-{suffix}.tsv"
            require(sha(source) == report["outcomes"][build]["observations"], "observation")
            detail = root / f"{build}-{suffix}.txt"
            hashes[detail.name] = sha(detail)
            require(hashes[detail.name] == hashes[build + "-ea.txt"], "supplement assertions")
            streams[build] = adjusted(source, detail, expected)
        require(
            report["outcomes"]["pin"]["observations"]
            == report["outcomes"]["master"]["observations"]
            and hashes[f"pin-{suffix}.txt"] == hashes[f"master-{suffix}.txt"],
            "builds",
        )
        results.append(grant_order.trace(streams["pin"], streams["combined"]))
    require(results[0] == results[1], "replay")
    return dict(
        changes=results[0],
        summary=sha(s),
        supplement=hashes,
        reader=sha(Path(grant_order.__file__)),
        checker=sha(Path(__file__)),
        java=sha(
            Path(__file__).resolve().parents[1] / "validation/differential/GrantNeighbors.java"
        ),
    )


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), sort_keys=True, indent=2))
