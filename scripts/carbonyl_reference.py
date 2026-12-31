"""Independent matching by RDKit SMARTS over preserved explicit H and written orders."""

from collections import Counter
from pathlib import Path
import json
import sys
from rdkit import Chem
from ccd import require, dump


def patterns(*, recursive=True):
    # N, O, S and the four halogens from the selection protocol.
    arms = ("#7", "#8", "#16", "#9,#17,#35,#53")
    rules = {}
    for key, (a, b) in {
        0x280: (0, 0),
        0x281: (0, 1),
        0x282: (0, 2),
        0x283: (0, 3),
        0x284: (1, 1),
        0x285: (1, 2),
        0x286: (1, 3),
        0x288: (2, 2),
        0x289: (2, 3),
        0x28A: (3, 3),
    }.items():
        rules[key] = f"[#6](=[#8])(-[{arms[a]}])-[{arms[b]}]"
    for end, base in [("#6", 0x290), ("#1", 0x298)]:
        for i, atom in enumerate(arms):
            # A recursive neighbour constraint allows a ring to reuse the
            # carbon neighbour as the second carbonyl carbon.
            if recursive:
                rules[base + i] = f"[#6;$([#6]-[{end}])](=[#8])-[{atom}]-[*]=[!#6;!#1]"
            else:
                rules[base + i] = f"[#6](=[#8])(-[{end}])-[{atom}]-[*]=[!#6;!#1]"
            rules[base + 4 + i] = f"[#6](=[#8])(-[{end}])-[{atom}]"
    compiled = {code: Chem.MolFromSmarts(text) for code, text in rules.items()}
    require(len(compiled) == 26 and all(compiled.values()), "patterns")
    return compiled


def matches(m, queries):
    centers = {}
    for code, q in queries.items():
        for hit in m.GetSubstructMatches(q, uniquify=False):
            centers.setdefault(hit[0], set()).add(code)
    counts = Counter()
    for values in centers.values():
        first = min(values)
        if len(values) > 1:
            require(0x290 <= first <= 0x29B and values == {first, first + 4}, "ambiguous rule")
        counts[first] += 1
    return sorted(counts.items())


def run(source, out):
    queries = patterns()
    direct = patterns(recursive=False)
    with source.open() as f, (out / "recursive.jsonl").open("x") as obs, (
        out / "linear.jsonl"
    ).open("x") as linear:
        for row in f:
            record = json.loads(row)
            mol = Chem.MolFromMolBlock(
                record["mol"], sanitize=False, removeHs=False, strictParsing=True
            )
            outcome = matches(mol, queries) if mol is not None else "!parse"
            plain = matches(mol, direct) if mol is not None else "!parse"
            print(dump([record["id"], plain]), file=linear)
            print(dump([record["id"], outcome]), file=obs)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
