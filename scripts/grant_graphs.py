"""Build participant expectations directly from lexical tokens before reading Java data."""

import argparse
from collections import Counter
import json
from pathlib import Path

from grant_stereo import scan, sha, require, dump


def charge(sign):
    if not sign:
        return 0
    if sign in ("+", "-"):
        return 1 if sign == "+" else -1
    return int(sign)


def molecule(text):
    nodes = scan(text)
    atoms = [[v["id"], v["z"], charge(v["charge"]), 0] for v in nodes]
    edges = sorted([i, j, order] for i, v in enumerate(nodes) for j, order in v["bonds"] if i < j)
    require(len(edges) * 2 == sum(len(n["bonds"]) for n in nodes), "adjacency")
    return [atoms, edges]


def prepare(methines, alkenes, out):
    counts = Counter()
    rows = {}
    sources = {}
    for name, folder in (("methines", methines), ("alkenes", alkenes)):
        filename = folder / "inputs.tsv"
        report = Path("reports") / (
            "grant-stereo.json" if name == "methines" else "grant-alkenes.json"
        )
        digest = json.loads(report.read_text())["selection"]["inputs"]
        require(sha(filename) == digest, "selected rows")
        sources[name] = digest
        with filename.open() as data:
            for line in data:
                i, s = line.rstrip("\n").split("\t")
                key = int(i)
                counts[name] += 1
                if key in rows:
                    counts["overlap"] += 1
                require(rows.setdefault(key, s) == s, "inconsistent row")
    require(len(rows) == len(set(rows.values())), "duplicate")
    out.mkdir(parents=True)
    with (out / "inputs.tsv").open("x") as inputs, (out / "prior.jsonl").open("x") as prior:
        for key, s in sorted(rows.items()):
            roles = []
            for role, text in zip(["left", "agents", "right"], s.split(">"), strict=True):
                molecules = []
                if text:
                    for part in text.split("."):
                        a, b = molecule(part)
                        molecules.append([a, b])
                        counts[role] += 1
                        counts["atoms"] += len(a)
                        counts["mapped"] += sum(n != 0 for n, *_ in a)
                        counts["charged"] += sum(q != 0 for _, _, q, _ in a)
                        counts["bonds"] += len(b)
                roles.append(molecules)
            counts["records"] += 1
            print(key, s, sep="\t", file=inputs)
            print(dump([key, roles]), file=prior)
    meta = dict(
        counts=counts,
        sources=sources,
        inputs=sha(out / "inputs.tsv"),
        prior=sha(out / "prior.jsonl"),
        scanner=sha(Path(__file__).with_name("grant_stereo.py")),
        selector=sha(Path(__file__)),
    )
    (out / "meta.json").write_text(dump(meta) + "\n")
    print(counts)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("methines", "alkenes", "out"):
        cli.add_argument(name, type=Path)
    prepare(**vars(cli.parse_args()))
