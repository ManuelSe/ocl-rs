"""Audit composition overlap using the split manifest without loading reserved structures."""

import argparse
from collections import Counter
from hashlib import file_digest, sha256
import json
from pathlib import Path

import rdkit
from rdkit import Chem


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def fingerprint(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def family(symbols):
    counts = Counter(s.upper() for s in symbols)
    key = ",".join(f"{s}{counts[s]}" for s in sorted(counts) if s not in {"H", "D", "T"})
    return sha256(("ocl-rs-ccd-v1/" + key).encode()).hexdigest()


def membership(lines):
    ids = set()
    partitions = {"development": Counter(), "holdout": Counter()}
    development = []
    for line in lines:
        name, code, group = line.rstrip("\n").split("\t")
        require(name and name not in ids, "missing or repeated ID")
        ids.add(name)
        require(len(code) == 64 and all(c in "0123456789abcdef" for c in code), "family")
        expected = "holdout" if int(code, 16) % 5 == 0 else "development"
        require(group == expected, "misplaced family")
        partitions[group][code] += 1
        if group == "development":
            development.append((name, code))
    return partitions, development


def check_development(expected, lines):
    table = Chem.GetPeriodicTable()
    for (name, code), raw in zip(expected, lines, strict=True):
        row = json.loads(raw)
        require(row["id"] == name, "development ID/order")
        # The dictionary uses X for atomic number zero (ASX and GLX).
        symbols = ("X" if a[0] == 0 else table.GetElementSymbol(a[0]) for a in row["atoms"])
        require(family(symbols) == code, "development composition")


def overlap(partition, panel):
    shared = partition.keys() & panel.keys()
    return dict(
        families=len(shared),
        ccdRows=sum(partition[k] for k in shared),
        panelRows=sum(panel[k] for k in shared),
    )


def controls():
    code = family(["O", "C", "C"])
    require(code == family(["C", "C", "H", "D", "T", "O"]), "hydrogen policy")
    require(code != family(["C", "O"]), "multiplicity")
    require(family(["Cl"]) != family(["C", "I"]), "two-letter element")
    group = "holdout" if int(code, 16) % 5 == 0 else "development"
    line = f"x\t{code}\t{group}"
    expected = [("x", code)]
    row = json.dumps({"id": "x", "atoms": [[6], [8], [6], [1]]})
    check_development(expected, [row])
    damaged = [
        lambda: membership([line, line]),
        lambda: membership([line.replace(group, "development" if group == "holdout" else "holdout")]),
        lambda: membership([line.replace(code, code[:63])]),
        lambda: check_development(expected, []),
        lambda: check_development(expected, [row, row]),
        lambda: check_development(expected, [row.replace('"x"', '"y"')]),
        lambda: check_development(expected, [row.replace("[8]", "[7]")]),
    ]
    for check in damaged:
        try:
            check()
        except ValueError:
            continue
        raise ValueError("accepted damaged input")
    require(overlap(Counter(a=2,b=1),Counter(a=4,c=1))
            == dict(families=1,ccdRows=2,panelRows=4), "duplicate weights")
    return len(damaged)


def main(ccd):
    reports = Path("reports")
    local = reports / "local"
    metadata = {k: json.loads((reports / (k + ".json")).read_text())
                for k in ["ccd", "nci", "alkanes", "chains"]}
    require(rdkit.__version__ == metadata["nci"]["rdkit"], "RDKit revision")
    paths = {
        "split": (ccd / "split.tsv", metadata["ccd"]["inputs"]["split.tsv"]),
        "reference": (ccd / "reference.jsonl", metadata["ccd"]["inputs"]["reference.jsonl"]),
        "nci": (local / "nci/first_5K.smi", metadata["nci"]["input"]),
        "chains": (local / "chains-11/inputs.smi", metadata["chains"]["inputs"]),
        "alkanes": (local / "alkanes-18-10/parents.csv", metadata["alkanes"]["inputs"]),
    }
    for path, expected in paths.values():
        require(fingerprint(path) == expected, "unrecognized " + path.name)
    with paths["split"][0].open() as f:
        partitions, development = membership(f)
    with paths["reference"][0].open() as f:
        check_development(development, f)
    panels = {}
    with paths["chains"][0].open() as f:
        panels["chains"] = Counter(family(line.strip()) for line in f)
    with paths["alkanes"][0].open() as f:
        sizes = Counter(line.count(",")+1 for line in f)
    require([sizes[n] for n in range(1,19)] == metadata["alkanes"]["counts"], "sizes")
    panels["alkanes"] = Counter({family("C"*n):count for n,count in sizes.items()})
    counts = Counter()
    with paths["nci"][0].open() as f:
        for line in f:
            text, _ = line.split()
            molecule = Chem.MolFromSmiles(text, sanitize=False)
            require(molecule is not None, "unparsed NCI input")
            counts[family("X" if a.GetAtomicNum() == 0 else a.GetSymbol() for a in molecule.GetAtoms())] += 1
    panels["nci"] = counts
    for name, panel in panels.items():
        key = "structures" if name == "alkanes" else "records"
        require(panel.total() == metadata[name][key], "incomplete " + name)
    panels["combined"] = sum(panels.values(), Counter())
    return dict(
        inputs={k:v for k,(_,v) in paths.items()}, validator=fingerprint(Path(__file__)),
        rdkit=rdkit.__version__, rejectedControls=controls(),
        partitions={k:dict(families=len(c),records=c.total()) for k,c in partitions.items()},
        overlap={name:dict(families=len(panel), records=panel.total(),
                           **{k:overlap(c,panel) for k,c in partitions.items()})
                 for name,panel in panels.items()},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ccd", type=Path, help="folder with split.tsv and development reference.jsonl")
    print(json.dumps(main(parser.parse_args().ccd),sort_keys=True,indent=2))
