"""Read written hydrogen counts for mapped atoms in the patent graph cohort."""

import argparse
from collections import Counter
import json
from pathlib import Path
from rdkit import Chem, rdBase

from grant_stereo import scan, require, sha, dump


def literal(text):
    counts = {}
    for node in scan(text):
        i = node["id"]
        if i:
            require(i not in counts, "duplicate")
            h = node["h"]
            counts[i] = 0 if h is None else int(h[1:] or "1")
    m = Chem.MolFromSmiles(text, sanitize=False)
    require(m is not None, "read")
    mapped = [(a.GetAtomMapNum(), a.GetNumExplicitHs()) for a in m.GetAtoms() if a.GetAtomMapNum()]
    require(sorted(mapped) == sorted(counts.items()), "H or map")
    return sorted(counts.items())


def prepare(source, out):
    digest = sha(source)
    require(
        digest == "9e844c55af7b256de18cd2afa8c8c6d587954833b80de40d85dc21b2b8ba5557", "selection"
    )
    out.mkdir(parents=True)
    tally = Counter()
    with source.open() as rows, (out / "inputs.tsv").open("x") as inputs, (
        out / "expected.jsonl"
    ).open("x") as expected:
        for line in rows:
            key, s = line.rstrip("\n").split("\t")
            left, _, right = s.split(">")
            for side, mols in (("L", left), ("R", right)):
                for j, text in enumerate(mols.split(".")):
                    pairs = literal(text)
                    if not pairs:
                        tally["unmapped"] += 1
                        continue
                    id = f"{key}.{side}.{j}"
                    print(id, text, sep="\t", file=inputs)
                    print(dump([id, pairs]), file=expected)
                    tally[side] += 1
                    tally["single" if len(scan(text)) == 1 else "larger"] += 1
                    for _, h in pairs:
                        tally[f"H{h}"] += 1
                        tally["mapped"] += 1
                        tally["hydrogens"] += h
    require(sha(source) == digest, "source")
    meta = dict(
        counts=tally,
        cohort=digest,
        rdkit=rdBase.rdkitVersion,
        selector=sha(Path(__file__)),
        scanner=sha(Path(__file__).with_name("grant_stereo.py")),
        inputs=sha(out / "inputs.tsv"),
        expected=sha(out / "expected.jsonl"),
    )
    (out / "meta.json").write_text(dump(meta) + "\n")
    print(tally)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "out"):
        cli.add_argument(name, type=Path)
    prepare(**vars(cli.parse_args()))
