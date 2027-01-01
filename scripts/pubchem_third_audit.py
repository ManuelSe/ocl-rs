"""Check third-sphere priorities from RDKit connectivity without using its descriptors."""

from collections import Counter
import json
from pathlib import Path
import sys

from rdkit import Chem, rdBase

from pubchem_split import require, sha


def audit(atom, predicted):
    def children(parent, source):
        return [b for b in parent.GetNeighbors() if b.GetIdx() != source.GetIdx()]

    def numbers(nodes):
        return tuple(sorted((v.GetAtomicNum() for v in nodes), reverse=True))

    arms = list(atom.GetNeighbors())
    prefix = {}
    for arm in arms:
        weights = []
        for bond in arm.GetBonds():
            endpoint = bond.GetOtherAtom(arm)
            if endpoint.GetIdx() != atom.GetIdx():
                weights.extend([endpoint] * int(bond.GetBondTypeAsDouble()))
        prefix[arm.GetIdx()] = (arm.GetAtomicNum(), numbers(weights))
    count = Counter(prefix.values())
    require(len(prefix) == 4 and len(count) < 4, "missing tie")
    seen = {atom.GetIdx(), *prefix}
    detailed = {}
    flat = {}
    for arm in arms:
        idx = arm.GetIdx()
        groups = []
        if count[prefix[idx]] > 1:
            require(arm.GetAtomicNum() == 6 and arm.GetDegree() == 4, "tied carbon")
            for child in children(arm, atom):
                tail = children(child, arm)
                for current in [child, *tail]:
                    require(current.GetIdx() not in seen, "revisit")
                    seen.add(current.GetIdx())
                require(
                    all(b.GetBondType() == Chem.BondType.SINGLE for b in child.GetBonds()), "order"
                )
                groups.append((child.GetAtomicNum(), numbers(tail)))
        # Compare tuples by parent first, then each parent's descendants.
        detailed[idx] = (prefix[idx], tuple(sorted(groups, reverse=True)))
        flat[idx] = (
            prefix[idx],
            tuple(sorted((v for _, row in groups for v in row), reverse=True)),
        )
    require(len(set(detailed.values())) == 4, "incomplete")
    require(sorted(detailed, key=detailed.get, reverse=True) == predicted, "priority")
    if len(set(flat.values())) != 4:
        return "lost"
    return "same" if sorted(flat, key=flat.get, reverse=True) == predicted else "reordered"


def run(data):
    selection = json.loads((data / "select.json").read_bytes())
    files = [data / filename for filename in ("requests.jsonl", "predictions.jsonl")]
    for file in files:
        require(sha(file) == selection[file.stem], "input")
    counts = Counter()
    with files[0].open() as q, files[1].open() as r:
        for line, row in zip(q, r, strict=True):
            item = json.loads(line)
            expected = json.loads(row)
            require(item["id"] == expected["id"], "id")
            mol = Chem.MolFromMolBlock(item["mol"], removeHs=False, sanitize=False)
            require(mol is not None, "mol")
            for site, (i, order, _) in zip(item["sites"], expected["labels"], strict=True):
                require(i == site, "site")
                counts[audit(mol.GetAtomWithIdx(i), order)] += 1
    require(counts.total() == selection["counts"]["third"], "population")
    return dict(rdkit=rdBase.rdkitVersion, flattened=counts, selection=sha(data / "select.json"))


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True, indent=2))
