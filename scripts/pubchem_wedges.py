"""Reproduce the PubChem disagreement using single-field edits and another reader."""

from collections import Counter
import argparse
import json
import os
from pathlib import Path
import subprocess

from rdkit import Chem, rdBase

from pubchem_graph import compare, expected
from pubchem_split import require, sha, dump
from pubchem_capture import READER, SPLIT


def classify(folder):
    require(sha(folder / "split.json") == SPLIT, "split binding")
    data = folder / "development.jsonl"
    require(sha(data) == json.loads((folder / "split.json").read_text())["development"], "source")
    issues = {}
    codes = Counter()
    for line in data.open():
        item = json.loads(line)
        t = item["mol"].splitlines()
        start = 4 + int(t[3][:3])
        m = int(t[3][3:6])
        edits = []
        for i in range(start, start + m):
            order, stereo = int(t[i][6:9]), int(t[i][9:12])
            codes[f"{order}/{stereo}"] += 1
            if order == 2 and stereo in (1, 6):
                edits.append(i)
        if edits:
            issues[item["id"]] = (t, edits)
    return issues, codes


def variants(issues):
    for cid, (rows, edits) in issues.items():
        for name in ("original", "plain", "single", "other"):
            lines = rows.copy()
            for i in edits:
                if name == "plain":
                    lines[i] = lines[i][:9] + "  0" + lines[i][12:]
                if name == "single":
                    lines[i] = lines[i][:6] + "  1" + lines[i][9:]
                if name == "other":
                    code = 7 - int(lines[i][9:12])
                    lines[i] = lines[i][:9] + f"{code:3d}" + lines[i][12:]
            key = cid + "-" + name
            yield dict(id=key, mol=key + "\n" + "\n".join(lines[1:]) + "\n")


def read(items, jar, gson, out):
    cp = os.pathsep.join(map(str, (out, jar, gson)))
    payload = "".join(dump(i) + "\n" for i in items).encode()
    captures = []
    for flag in ("-ea", "-da"):
        captures.append(
            subprocess.run(
                ["java", flag, "-cp", cp, "CcdReader"],
                input=payload,
                stdout=subprocess.PIPE,
                timeout=60,
                check=True,
            ).stdout
        )
    require(captures[0] == captures[1], "assertion difference")
    return captures[0]


def verify(items, capture):
    grouped = {}
    for item, line in zip(items, capture.splitlines(), strict=True):
        cid, name = item["id"].split("-")
        row = json.loads(line)
        require(
            compare(item, row) == ([] if name in ("plain", "single") else ["order"]), "Java fields"
        )
        atoms, bonds = expected(item)
        r = Chem.MolFromMolBlock(item["mol"], sanitize=False, removeHs=False, strictParsing=True)
        require(r is not None and r.GetNumAtoms() == len(atoms), "RDKit parse")
        edges = []
        for b in r.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            edges.append([min(i, j), max(i, j), b.GetBondTypeAsDouble()])
        require(sorted(edges) == bonds, "RDKit orders")
        grouped.setdefault(cid, {})[name] = row["bonds"]
    for v in grouped.values():
        require(v["original"] == v["other"] == v["single"] != v["plain"], "stereo precedence")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("folder", "out", "gson", "pin", "master", "combined"):
        cli.add_argument(arg, type=Path)
    opt = cli.parse_args()
    issues, codes = classify(opt.folder)
    require(len(issues) == 8 and sum(len(e) for _, e in issues.values()) == 25, "wedge count")
    items = list(variants(issues))
    opt.out.mkdir(parents=True, exist_ok=False)
    cp = os.pathsep.join(map(str, (opt.pin, opt.gson)))
    subprocess.run(
        ["javac", "-proc:none", "-cp", cp, "-d", opt.out, READER], check=True, timeout=60
    )
    builds = {}
    for build in ("pin", "master", "combined"):
        jar = getattr(opt, build)
        result = read(items, jar, opt.gson, opt.out)
        path = opt.out / (build + ".jsonl")
        path.write_bytes(result)
        verify(items, result)
        builds[build] = dict(library=sha(jar), capture=sha(path))
    summary = dict(
        codes=codes,
        edits={k: len(e) for k, (_, e) in issues.items()},
        builds=builds,
        reader=sha(READER),
        comparator=sha(Path(__file__)),
        rdkit=rdBase.rdkitVersion,
        split=SPLIT,
        gson=sha(opt.gson),
    )
    (opt.out / "summary.json").write_text(dump(summary) + "\n")
    print(codes, summary["edits"])


if __name__ == "__main__":
    main()
