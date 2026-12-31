"""Can every shifted edge be placed inside an independently perceived aromatic system?"""

import argparse
from collections import Counter
import json
from pathlib import Path

from rdkit import Chem, rdBase

from grant_graphs import sha, require


def labels(part):
    nodes, edges = part
    weights = [[] for _ in nodes]
    for i, j, w in edges:
        weights[i].append(w)
        weights[j].append(w)
    return [(*a, tuple(sorted(b))) for a, b in zip(nodes, weights, strict=True)]


def aromatic(text, part):
    m = Chem.MolFromSmiles(text, sanitize=False)
    require(m is not None, "parse")
    nodes, edges = part
    require(
        nodes
        == [
            [a.GetAtomMapNum(), a.GetSymbol(), a.GetFormalCharge(), a.GetIsotope()]
            for a in m.GetAtoms()
        ],
        "atoms",
    )
    require(
        edges
        == sorted(
            [*sorted([b.GetBeginAtomIdx(), b.GetEndAtomIdx()]), int(b.GetBondTypeAsDouble())]
            for b in m.GetBonds()
        ),
        "edges",
    )
    status = Chem.SanitizeMol(m, catchErrors=True)
    if status:
        return None
    return {
        tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
        for b in m.GetBonds()
        if b.GetIsAromatic()
    }


def encode(part, tags, flex=()):
    g = Chem.RWMol()
    for tag in labels(part):
        atom = Chem.Atom(6)
        atom.SetNoImplicit(True)
        atom.SetIsotope(tags[tag])
        g.AddAtom(atom)
    for i, j, w in part[1]:
        g.AddBond(i, j, Chem.BondType.values[w])
        if (min(i, j), max(i, j)) in flex and w <= 2:
            g.ReplaceBond(g.GetNumBonds() - 1, Chem.BondFromSmarts("-,="))
    return g


def check(text, prior, decoded, ordered):
    parts = text.split(".") if text else []
    require(len(parts) == len(prior) == len(decoded), "components")
    tags = {
        v: i + 1
        for i, v in enumerate(sorted({t for part in prior + decoded for t in labels(part)}))
    }
    targets = [encode(p, tags) for p in decoded]
    choices = []
    for i, (s, p) in enumerate(zip(parts, prior, strict=True)):
        exact = encode(p, tags)
        eligible = [
            j
            for j, t in enumerate(targets)
            if (not ordered or i == j)
            and (t.GetNumAtoms(), t.GetNumBonds()) == (exact.GetNumAtoms(), exact.GetNumBonds())
        ]
        subset = {j for j in eligible if targets[j].HasSubstructMatch(exact)}
        if len(subset) != len(eligible):
            flex = aromatic(s, p)
            if flex is None:
                return "sanitize"
            if flex:
                query = encode(p, tags, flex)
                subset.update(j for j in eligible if targets[j].HasSubstructMatch(query))
        choices.append(subset)
    # A wildcard query is directional. Greedy component pairing is insufficient.
    choices.sort(key=len)

    def assign(i, used):
        return i == len(choices) or any(assign(i + 1, used | {j}) for j in choices[i] - used)

    return "aromatic" if assign(0, set()) else "outside"


def audit(data, capture, diff, out, summary, build):
    meta = json.loads((data / "meta.json").read_text())
    require(
        meta["prior"] == sha(data / "prior.jsonl") and meta["inputs"] == sha(data / "inputs.tsv"),
        "data",
    )
    binding = dict(
        capture=sha(capture),
        diff=sha(diff),
        manifest=sha(data / "meta.json"),
        audit=sha(Path(__file__)),
        rdkit=rdBase.rdkitVersion,
    )
    report = json.loads(summary.read_text())
    result = report["outcomes"][build]
    require(
        meta == report["selection"]
        and all(result[k] == binding[k] for k in ("manifest", "capture", "diff")),
        "native evidence",
    )
    binding["summary"] = sha(summary)
    binding["build"] = build
    expected = set()
    wanted = Counter()
    for line in diff.read_text().splitlines():
        n, k, h, status = line.split("\t")
        require(status == "cycle" and k in ("1", "2"), "classification")
        key = (int(n), int(k), int(h))
        require(key not in expected, "duplicate")
        expected.add(key)
        wanted[f"{k}/{h}/cycle"] += 1
    require(
        wanted
        and wanted == Counter({k: v for k, v in result["counts"].items() if k.endswith("/cycle")}),
        "scope",
    )
    counts = Counter()
    with (data / "inputs.tsv").open() as strings, (
        data / "prior.jsonl"
    ).open() as ref, capture.open() as obs, out.open("x") as issues:
        for seq, line, row in zip(strings, ref, obs, strict=True):
            n, s = seq.rstrip("\n").split("\t")
            i, prior = json.loads(line)
            j, *stages = json.loads(row)
            require(int(n) == i == j, "order")
            for h, text in enumerate(s.split(">")):
                for k in (1, 2):
                    key = (i, k, h)
                    if key not in expected:
                        continue
                    expected.remove(key)
                    status = check(text, prior[h], stages[k][h], k == 2 or h == 1)
                    counts[f"{k}/{h}/{status}"] += 1
                    if status != "aromatic":
                        print(*key, status, sep="\t", file=issues)
    require(not expected, "incomplete")
    require(out.stat().st_size == 0, "unexplained shifts")
    require(
        binding["capture"] == sha(capture)
        and binding["diff"] == sha(diff)
        and binding["summary"] == sha(summary),
        "changed inputs",
    )
    return dict(**binding, counts=counts, issues=sha(out))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "capture", "diff", "out", "summary"):
        cli.add_argument(name, type=Path)
    cli.add_argument("build", choices=("pin", "master", "combined"))
    print(json.dumps(audit(**vars(cli.parse_args())), indent=2, sort_keys=True))
