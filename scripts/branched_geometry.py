"""Read substituted alkene geometry with RDKit independently of the lexical scanner."""

from collections import Counter
from pathlib import Path
import json
import sys

from rdkit import Chem, rdBase
from ccd import require, sha


def parse(source):
    mol = Chem.MolFromSmiles(source, sanitize=False)
    require(mol is not None, "parse")
    Chem.GetSymmSSSR(mol)
    Chem.SetBondStereoFromDirections(mol)
    by_map = {}
    for atom in mol.GetAtoms():
        number = atom.GetAtomMapNum()
        if number:
            require(number not in by_map, "duplicate map")
            by_map[number] = atom.GetIdx()
    return mol, by_map


def relation(graph, pair, outer):
    answer = directed_relation(graph, pair, outer)
    require(any(n[0] for n in outer), "unbranched")
    return answer


def directed_relation(graph, pair, outer):
    mol, by_map = graph
    require(len(pair) == len(outer) == 2 and 0 < pair[0] < pair[1], "endpoint order")
    require(all(m in by_map for m in pair), "endpoint map")
    bond = mol.GetBondBetweenAtoms(*(by_map[m] for m in pair))
    require(
        bond is not None and bond.GetBondType() == Chem.BondType.DOUBLE and not bond.IsInRing(),
        "double",
    )
    stereo = bond.GetStereo()
    require(stereo in (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOCIS), "direction")
    anchors = list(bond.GetStereoAtoms())
    require(len(anchors) == 2, "stereo references")
    # RDKit lists stereo references in the bond's begin/end order.
    ends = [bond.GetBeginAtom(), bond.GetEndAtom()]
    backwards = ends[0].GetAtomMapNum() == pair[1]
    changes = 0
    for pos, atom in enumerate(ends):
        expected = outer[1 - pos if backwards else pos]
        require(atom.GetAtomicNum() == 6 and atom.GetFormalCharge() == 0, "endpoint chemistry")
        neighbors = []
        for link in atom.GetBonds():
            if link.GetIdx() == bond.GetIdx():
                continue
            other = link.GetOtherAtom(atom)
            require(
                link.GetBondType() == Chem.BondType.SINGLE and other.GetAtomMapNum(), "outer bond"
            )
            neighbors.append(other)
        maps = [n.GetAtomMapNum() for n in neighbors]
        actual = sorted(maps + [0] * atom.GetNumExplicitHs())
        require(len(actual) == 2 and actual[0] < actual[1] and actual == expected, "adjacency")
        if len(neighbors) == 2 and neighbors[0].GetAtomicNum() == neighbors[1].GetAtomicNum():
            require(
                all(
                    n.GetAtomicNum() == 6
                    and n.GetFormalCharge() == 0
                    and n.GetNumExplicitHs() + sum(x.GetBondTypeAsDouble() for x in n.GetBonds())
                    == 4
                    for n in neighbors
                )
                and neighbors[0].GetNumExplicitHs() != neighbors[1].GetNumExplicitHs(),
                "carbon tie",
            )
        anchor = mol.GetAtomWithIdx(anchors[pos]).GetAtomMapNum()
        require(anchor in maps, "reference adjacency")
        changes += int(anchor != actual[1])
    opposite = stereo == Chem.BondStereo.STEREOTRANS
    return (1 if opposite ^ bool(changes % 2) else 2), changes, backwards


def check(data, manifest):
    inputs, sites = data / "inputs.tsv", data / "sites.jsonl"
    binding = (sha(inputs), sha(sites))
    meta = json.loads(manifest.read_text())
    require(binding == (meta["inputs"], meta["sites"]), "selection")
    counts = Counter()
    flips = Counter()
    failures = []
    previous = 0
    selector = str.maketrans("/\\", "\\/")
    with inputs.open() as lines, sites.open() as refs, rdBase.BlockLogs():
        for line, ref in zip(lines, refs, strict=True):
            key, reaction = line.rstrip("\n").split("\t")
            item = json.loads(ref)
            row = int(key)
            require(previous < row == item["row"] and item["sites"], "record alignment")
            pairs = [tuple(site[0]) for site in item["sites"]]
            require(len(pairs) == len(set(pairs)), "duplicate pair")
            previous = row
            counts["rows"] += 1
            counts["sites"] += len(item["sites"])
            left, _, right = reaction.split(">")
            for role, source in enumerate([left, right]):
                for reverse, text in enumerate([source, source.translate(selector)]):
                    try:
                        graph = parse(text)
                    except (ValueError, RuntimeError):
                        failures.append([row, role, reverse, None, "parse"])
                        continue
                    for position, (pair, outer, p, q) in enumerate(item["sites"]):
                        try:
                            parity, changes, backwards = relation(graph, pair, outer)
                            require(parity == (p, q)[role], "relation")
                        except ValueError as exc:
                            failures.append([row, role, reverse, position, str(exc)])
                            continue
                        except RuntimeError:
                            failures.append([row, role, reverse, position, "RDKit"])
                            continue
                        if reverse:
                            counts["reversed"] += 1
                        else:
                            counts["opposite" if parity == 1 else "same"] += 1
                            counts["backwards"] += int(backwards)
                            flips[changes] += 1
    require(binding == (sha(inputs), sha(sites)) and previous > 0, "input changed")
    if not failures:
        n = 2 * counts["sites"]
        require(
            counts["opposite"] + counts["same"] == counts["reversed"] == sum(flips.values()) == n,
            "missing comparison",
        )
    return dict(
        inputs=binding[0],
        sites=binding[1],
        checker=sha(Path(__file__)),
        rdkit=rdBase.rdkitVersion,
        counts=counts,
        referenceChanges=flips,
        failures=failures,
    )


if __name__ == "__main__":
    result = check(*map(Path, sys.argv[1:]))
    print(json.dumps(result, indent=2, sort_keys=True))
    require(not result["failures"], "disagreement")
