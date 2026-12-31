"""Independently check map labels and tetrahedral signs in RDKit."""

import argparse
from collections import Counter
import json
from pathlib import Path
from rdkit import Chem, rdBase
from ccd import partition
from grant_stereo import require, sha, dump


def rdkit(text, sites):
    m = Chem.MolFromSmiles(text, sanitize=False)
    require(m is not None, "RDKit parse")
    labels = {}
    signs = {}
    for atom in m.GetAtoms():
        n = atom.GetAtomMapNum()
        if not n:
            continue
        require(n not in labels, "duplicate")
        labels[n] = atom.GetSymbol()
        if n in sites:
            order = [a.GetAtomMapNum() for a in atom.GetNeighbors()]
            require(sorted(order) == sites[n] and atom.GetNumExplicitHs() == 1, "methine")
            tag = atom.GetChiralTag()
            require(
                tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW),
                "marker",
            )
            # Rotate the smallest mapped atom to the first position, an even permutation.
            i = order.index(min(order))
            reverse = order[(i + 1) % 3] > order[(i + 2) % 3]
            signs[n] = 1 if (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW) != reverse else 2
    return labels, signs


def check(root, out):
    meta = json.loads((root / "manifest.json").read_text())
    require(
        sha(root / "inputs.tsv") == meta["inputs"]
        and sha(root / "expected.jsonl") == meta["expectations"],
        "source",
    )
    counts = Counter()
    with (root / "inputs.tsv").open() as inputs, (root / "expected.jsonl").open() as cases:
        for row, case in zip(inputs, cases, strict=True):
            i, s = row.rstrip().split("\t")
            e = json.loads(case)
            require(e["row"] == int(i), "row")
            l, agents, r = s.split(">")
            require(
                partition([label for _, label in e["atoms"]]) == (e["group"], "development"),
                "product group",
            )
            overlaps = set()
            for role, parts in (("reactant", l), ("agent", agents)):
                if not parts:
                    continue
                for part in parts.split("."):
                    fragment = Chem.MolFromSmiles(part, sanitize=False)
                    require(fragment is not None, "fragment")
                    group, side = partition([a.GetSymbol() for a in fragment.GetAtoms()])
                    if side == "holdout":
                        overlaps.add(role)
                        ids = {a.GetAtomMapNum() for a in fragment.GetAtoms()}
                        if any(t[0] in ids for t in e["sites"]):
                            overlaps.add("checked")
            counts["compositionOverlap"] += bool(overlaps)
            for role in overlaps:
                counts[role + "Overlap"] += 1
            for j, text in enumerate((l, r)):
                labels, signs = rdkit(text, {t[0]: t[1] for t in e["sites"]})
                require(labels == dict(e["atoms"]), f"atom {i}")
                require(signs == {t[0]: t[2 + j] for t in e["sites"]}, f"configuration {i}")
                counts["atoms"] += len(labels)
                counts["sites"] += len(signs)
                counts["sides"] += 1
    require(counts["sides"] == 2 * meta["counts"]["selected"], "incomplete")
    with out.open("x") as f:
        print(
            dump(
                dict(
                    rdkit=rdBase.rdkitVersion,
                    manifest=sha(root / "manifest.json"),
                    counts=counts,
                    check=sha(Path(__file__)),
                )
            ),
            file=f,
        )
    print(counts)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "out"):
        cli.add_argument(name, type=Path)
    check(**vars(cli.parse_args()))
