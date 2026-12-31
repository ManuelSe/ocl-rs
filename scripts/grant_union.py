"""Unite two development selections without counting shared rows twice."""

import json
import sys
from pathlib import Path
from grant_stereo import require, sha, dump

ROOT = Path(__file__).resolve().parents[1]


def cases(folder, meta):
    require(json.loads((folder / "manifest.json").read_text()) == meta, "input manifest")
    data = folder / "inputs.tsv"
    checks = folder / "expected.jsonl"
    require(sha(data) == meta["inputs"] and sha(checks) == meta["expectations"], "data")
    last = 0
    with data.open() as lines, checks.open() as expected:
        for line, entry in zip(lines, expected, strict=True):
            key, text = line.rstrip("\n").split("\t")
            ref = json.loads(entry)
            require(ref["row"] == int(key) > last, "row")
            last = int(key)
            yield last, text, ref


def combine(first, second):
    text, ref = first
    other, alt = second
    require(text == other, "different strings")
    require(
        {k: v for k, v in ref.items() if k != "sites"}
        == {k: v for k, v in alt.items() if k != "sites"},
        "incompatible maps",
    )
    sites = sorted(ref["sites"] + alt["sites"])
    require(len(set(t[0] for t in sites)) == len(sites), "shared site")
    return text, dict(ref, sites=sites)


def select(ordinary, rings, out):
    pool = {}
    shared = 0
    inputs = {}
    for folder, key in ((ordinary, "stereo"), (rings, "rings")):
        meta = json.loads((ROOT / f"reports/grant-{key}.json").read_text())["selection"]
        inputs[key] = sha(folder / "manifest.json")
        for i, text, ref in cases(folder, meta):
            if i in pool:
                shared += 1
                pool[i] = combine(pool[i], (text, ref))
            else:
                pool[i] = (text, ref)
    require(len(set(t for t, _ in pool.values())) == len(pool) == 32542 and shared == 5640, "size")
    n = sum(len(e["sites"]) for _, e in pool.values())
    require(n == 49270, "sites")
    out.mkdir(parents=True)
    with (out / "inputs.tsv").open("x") as strings, (out / "expected.jsonl").open("x") as expected:
        for key, (text, ref) in sorted(pool.items()):
            print(key, text, sep="\t", file=strings)
            print(dump(ref), file=expected)
    report = dict(
        records=len(pool),
        shared=shared,
        sites=n,
        sources=inputs,
        selector=sha(Path(__file__)),
        inputs=sha(out / "inputs.tsv"),
        expectations=sha(out / "expected.jsonl"),
    )
    (out / "manifest.json").write_text(dump(report) + "\n")


if __name__ == "__main__":
    select(*map(Path, sys.argv[1:]))
