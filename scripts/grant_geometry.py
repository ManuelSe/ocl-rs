"""Confirm the direct slash reading and every mapped endpoint independently."""

import json
from collections import Counter
from rdkit import Chem, rdBase
from grant_alkenes import require, dump, sha, Path


def check(data, out):
    meta = json.loads((data / "manifest.json").read_text())
    require(
        sha(data / "inputs.tsv") == meta["inputs"]
        and sha(data / "expected.jsonl") == meta["expectations"],
        "inputs",
    )
    tally = Counter()
    with (data / "inputs.tsv").open() as records, (data / "expected.jsonl").open() as refs:
        for line, row in zip(records, refs, strict=True):
            key, s = line.rstrip().split("\t")
            e = json.loads(row)
            require(e["row"] == int(key), "row")
            l, _, r = s.split(">")
            for i, side in enumerate((l, r)):
                m = Chem.MolFromSmiles(side, sanitize=False)
                require(m is not None, "parse")
                Chem.GetSymmSSSR(m)
                Chem.SetBondStereoFromDirections(m)
                bymap = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
                for pair, outer, p, q in e["sites"]:
                    x, y = (bymap[n] for n in pair)
                    b = m.GetBondBetweenAtoms(x, y)
                    require(
                        b is not None and b.GetBondTypeAsDouble() == 2 and not b.IsInRing(),
                        "double",
                    )
                    for j, k, idx in ((x, y, 0), (y, x, 1)):
                        a = m.GetAtomWithIdx(j)
                        require(
                            a.GetAtomicNum() == 6
                            and a.GetNumExplicitHs() == 1
                            and [u.GetAtomMapNum() for u in a.GetNeighbors() if u.GetIdx() != k]
                            == [outer[idx]],
                            "adjacency",
                        )
                    t = b.GetStereo()
                    expected = (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOCIS)[
                        (p, q)[i] - 1
                    ]
                    require(t == expected, f"row {key} {t} != {expected}")
                    tally[str(t)] += 1
    require(sum(tally.values()) == 2 * sum(meta["types"].values()), "count")
    result = dict(
        counts=tally,
        manifest=sha(data / "manifest.json"),
        checker=sha(Path(__file__)),
        rdkit=rdBase.rdkitVersion,
    )
    out.write_text(dump(result) + "\n")
    print(tally)


if __name__ == "__main__":
    import sys

    check(*map(Path, sys.argv[1:]))
