"""Compare four-ligand configurations after independent and Java reaction parses."""

from collections import Counter
import json
from pathlib import Path
import sys
from grant_four import orient, require, sha, dump
from grant_transit import STAGES


def independent(text, ref, side, sanitize):
    from rdkit import Chem

    m = Chem.MolFromSmiles(text, sanitize=sanitize)
    if m is None:
        for site, *_ in ref["sites"]:
            yield "unreadable", site
        return
    bymap = {}
    for a in m.GetAtoms():
        k = a.GetAtomMapNum()
        if k:
            require(k not in bymap, "repeated map")
            bymap[k] = a
    require({k: a.GetSymbol() for k, a in bymap.items()} == dict(ref["atoms"]), "labels")
    # Remove atom maps as a source of ligand distinction.
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    if sanitize:
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    numbers = {a.GetIdx(): k for k, a in bymap.items()}
    for site, ligands, p, q, _ in ref["sites"]:
        a = bymap[site]
        require(a.GetSymbol() == "C" and a.GetNumExplicitHs() == 0 and a.GetDegree() == 4, "center")
        order = [numbers[b.GetIdx()] for b in a.GetNeighbors()]
        require(sorted(order) == ligands, "ligand maps")
        tag = a.GetChiralTag()
        bits = {Chem.ChiralType.CHI_TETRAHEDRAL_CW: 1, Chem.ChiralType.CHI_TETRAHEDRAL_CCW: 2}
        if tag not in bits:
            yield "absent", site
            continue
        parity = bits[tag]
        for i, target in enumerate(ligands):
            j = order.index(target)
            if i != j:
                order[i], order[j] = order[j], order[i]
                parity = 3 - parity
        yield ("match" if parity == (p, q)[side] else "opposite"), site


def check_role(role, e, j):
    fields = {}
    for atom in role.split(","):
        k, label, *rest = atom.split(":")
        require(int(k) not in fields, "duplicate map")
        fields[int(k)] = (label, list(map(int, rest)))
    if {k: v[0] for k, v in fields.items()} != dict(e["atoms"]):
        return [("labels", 0)]
    outcome = []
    for site, neighbours, p, q, _ in e["sites"]:
        actual = fields[site][1]
        if len(actual) != 6 or sorted(actual[2:]) != neighbours or actual[1] != 0:
            code = "neighbours"
        elif actual[0] not in (1, 2):
            code = f"missing{actual[0]}"
        elif orient(actual[2:], actual[0]) != (p, q)[j]:
            code = "opposite"
        else:
            code = "match"
        outcome.append((code, site))
    return outcome


def check(data, source, b, errors):
    counts = Counter()
    rows = 0

    def record(stage, j, issues):
        for result, id in issues:
            counts[f"{stage}/{j}/{result}"] += 1
            if result != "match":
                print(b, key, stage, j, result, id, sep="\t", file=errors)

    with (data / "expected.jsonl").open() as refs, source.open() as raw:
        for line, case in zip(raw, refs, strict=True):
            ref = json.loads(case)
            key, *fields = line.rstrip("\n").split("\t")
            require(str(ref["row"]) == key, "order")
            rows += 1
            if b == "rdkit":
                require(len(fields) == 1, "input width")
                l, _, r = fields[0].split(">")
                for j, text in enumerate((l, r)):
                    for sanitize in [False, True]:
                        record(str(sanitize), j, independent(text, ref, j, sanitize))
            else:
                require(len(fields) == 2 * len(STAGES), "stages")
                for i, value in enumerate(fields):
                    record(
                        STAGES[i // 2],
                        i % 2,
                        [(value, 0)] if value.startswith("!") else check_role(value, ref, i % 2),
                    )
    return rows, counts


def fragments(data):
    from rdkit import Chem

    issues = Counter()
    checked = 0
    with (data / "inputs.tsv").open() as raw, (data / "expected.jsonl").open() as cases:
        for row, ref in zip(raw, cases, strict=True):
            ref = json.loads(ref)
            key, s = row.rstrip("\n").split("\t")
            require(int(key) == ref["row"], "fragment order")
            for side, text in enumerate(s.split(">")[::2]):
                seen = set()
                for frag in text.split("."):
                    m = Chem.MolFromSmiles(frag, sanitize=False)
                    require(m is not None, "fragment parse")
                    ids = {a.GetAtomMapNum() for a in m.GetAtoms()} - {0}
                    sites = [s for s in ref["sites"] if s[0] in ids]
                    for problem in Chem.DetectChemistryProblems(m):
                        require(
                            not sites and problem.GetType() == "AtomValenceException",
                            "site fragment",
                        )
                        a = m.GetAtomWithIdx(problem.GetAtomIdx())
                        valence = sum(b.GetBondTypeAsDouble() for b in a.GetBonds())
                        issues[f"{side}/{a.GetSymbol()}/{valence}"] += 1
                    if not sites:
                        continue
                    subset = dict(sites=sites, atoms=[a for a in ref["atoms"] if a[0] in ids])
                    for verdict, id in independent(frag, subset, side, True):
                        require(verdict == "match" and id not in seen, "fragment comparison")
                        seen.add(id)
                        checked += 1
                require(seen == {s[0] for s in ref["sites"]}, "site coverage")
    require(checked == 15674, "fragment count")
    return dict(checked=checked, otherFragmentProblems=issues)


def report(root, probe, jars, local):
    import rdkit, grant_four, grant_rings, grant_stereo, grant_transit

    data = root / "data1"
    meta = json.loads((data / "manifest.json").read_bytes())
    require(meta["selector"] == sha(Path(grant_four.__file__)), "selector")
    require(meta["counts"]["selected"] == 5461 and sum(meta["changes"].values()) == 7837, "panel")
    for d in [data, root / "data2"]:
        require(json.loads((d / "manifest.json").read_bytes()) == meta, "manifest")
        for file, k in [("inputs.tsv", "inputs"), ("expected.jsonl", "expectations")]:
            require(sha(d / file) == meta[k], "source")
    records = dict(
        panel=meta,
        rdkit=rdkit.__version__,
        tools={
            Path(f).name: sha(Path(f))
            for f in [__file__, grant_rings.__file__, grant_stereo.__file__, grant_transit.__file__]
        },
    )
    if local:
        records["fragments"] = fragments(data)
        return records, True
    builds = dict(zip(("pin", "master", "combined"), map(sha, jars), strict=True))
    records.update(builds=builds, probe=sha(probe), results={})
    ok = True
    for b in [*builds, "rdkit"]:
        source = root / f"{b}-ea.tsv" if b != "rdkit" else data / "inputs.tsv"
        digest = sha(source)
        if b != "rdkit":
            require(digest == sha(root / f"{b}-da.tsv"), "assertions")
        errors = root / f"{b}-differences.tsv"
        with errors.open("w") as out:
            n, counts = check(data, source, b, out)
        require(n == 5461 and sha(source) == digest, "records")
        stages = STAGES if b != "rdkit" else ["True", "False"]
        ok &= counts == {f"{s}/{j}/match": 7837 for s in stages for j in [0, 1]}
        records["results"][b] = dict(counts=counts, capture=digest, differences=sha(errors))
    return records, ok


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--fragments", action="store_true")
    cli.add_argument("--probe", type=Path)
    cli.add_argument("--jars", type=Path, nargs=3)
    args = cli.parse_args()
    if not args.fragments and not (args.probe and args.jars):
        cli.error("Supply --probe and --jars")
    records, ok = report(args.root, args.probe, args.jars, args.fragments)
    print(dump(records))
    sys.exit(0 if ok else 2)
