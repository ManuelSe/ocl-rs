"""Cross-check the source graphs and explain raw differences between builds."""

from collections import Counter
import json
from pathlib import Path
import sys
from rdkit import Chem, rdBase
from grant_graphs import sha, require


def validate(text, part):
    m = Chem.MolFromSmiles(text, sanitize=False)
    require(m is not None, "read")
    atoms = [
        [a.GetAtomMapNum(), a.GetSymbol(), a.GetFormalCharge(), a.GetIsotope()]
        for a in m.GetAtoms()
    ]
    bonds = sorted(
        [*sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()]), b.GetBondTypeAsDouble()]
        for b in m.GetBonds()
    )
    require([atoms, bonds] == part, "lexical graph")


def compare(a, b, tally):
    for stage, (left, right) in enumerate(zip(a, b, strict=True)):
        for role, (prior, observed) in enumerate(zip(left, right, strict=True)):
            for (nodes, edges), (atoms, bonds) in zip(prior, observed, strict=True):
                require(nodes == atoms, "atom sequence")
                for u, v in zip(edges, bonds, strict=True):
                    if u != v:
                        i, j, w = u
                        require(w == 1 and v == [j, i, 1], "bond change")
                        tally[f"{stage}/{role}/reversed"] += 1


def review(data, folder):
    summary = folder / "summary.json"
    report = json.loads(summary.read_text())
    selection = report["selection"]
    cases = data / "inputs.tsv"
    prior = data / "prior.jsonl"
    paths = {k: folder / (k + "-ea.jsonl") for k in ("pin", "master", "combined")}

    def verify():
        require(sha(cases) == selection["inputs"] and sha(prior) == selection["prior"], "data")
        for k, p in paths.items():
            require(sha(p) == report["outcomes"][k]["capture"], "capture")
        require(report["outcomes"]["pin"] == report["outcomes"]["master"], "different master")

    verify()
    tally = Counter()
    with cases.open() as source, prior.open() as graphs, paths["pin"].open() as pin, paths[
        "combined"
    ].open() as combined:
        for raw, line, a, b in zip(source, graphs, pin, combined, strict=True):
            key, s = raw.rstrip("\n").split("\t")
            i, roles = json.loads(line)
            require(int(key) == i, "record")
            for text, parts in zip(s.split(">"), roles, strict=True):
                strings = text.split(".") if text else []
                for token, part in zip(strings, parts, strict=True):
                    validate(token, part)
                    tally["components"] += 1
                    tally["atoms"] += len(part[0])
                    tally["bonds"] += len(part[1])
            tally["records"] += 1
            if a != b:
                tally["changed"] += 1
                u, *first = json.loads(a)
                v, *second = json.loads(b)
                require(u == v == i, "capture ID")
                compare(first, second, tally)
    verify()
    return dict(
        summary=sha(summary), counts=tally, review=sha(Path(__file__)), rdkit=rdBase.rdkitVersion
    )


if __name__ == "__main__":
    print(json.dumps(review(*map(Path, sys.argv[1:])), indent=2, sort_keys=True))
