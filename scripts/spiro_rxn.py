"""Follow enantiomeric CCD spiro systems through mapped RXN records."""

import argparse
from collections import Counter
from copy import deepcopy
from itertools import permutations, product
import json
import os
from pathlib import Path
import subprocess

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions as reactions, rdDepictor

import alkene_rxn as alkene
from ccd_rxn import PATHS, ROOT, digest, handed, require
from cyclic_rxn import (
    Expected,
    EXTERNAL,
    ENANTIOMER,
    external,
    pair,
    rejected,
    write_expectations,
)
from mixed_rxn import label
from rdkit_rxn import invoke

# Each S record defines heavy-atom roles shared by its R partner.
# Entries give the two simple cycles (junction first), the centre and the
# four ligands in descending priority. All row numbers are one-based.
PAIRS = {
    ("A1AP9", "ZV5"): (((9, 11, 6, 5, 8), (9, 4, 1, 3, 2, 10)), 9, (11, 8, 4, 10)),
    ("A1BFR", "NZ7"): (((5, 12, 2, 3, 14, 4), (5, 6, 11, 15, 7)), 5, (12, 4, 7, 6)),
    ("A1KTO", "A1KPM"): (((5, 4, 1, 2, 8, 3), (5, 6, 9, 7)), 1, (10, 2, 4, 12)),
}
# The first two pairs have no H at the centre. In the third, H is row 12.
ZV5 = (12, 4, 5, 6, 1, 8, 7, 9, 11, 3, 2, 10)
NAMES = {name for names in PAIRS for name in names}


def load(folder, manifest):
    def selected(filename):
        path = folder / filename
        require(digest(path) == manifest["inputs"][filename], "development projection")
        with path.open() as f:
            return {r["id"]: r for r in map(json.loads, f) if r["id"] in NAMES}

    data = selected("reference.jsonl")
    blocks = selected("requests.jsonl")
    require(data.keys() == blocks.keys() == NAMES, "missing spiro compound")
    result = {}
    for name, row in data.items():
        m = Chem.MolFromMolBlock(blocks[name]["mol"], removeHs=False)
        require(
            m and m.GetConformer().Is3D() and m.GetIntProp("_MolFileChiralFlag") == 1,
            "3D source",
        )
        for i, (atom, src) in enumerate(zip(m.GetAtoms(), row["atoms"], strict=True)):
            require(
                [
                    atom.GetAtomicNum(),
                    atom.GetIsotope(),
                    atom.GetFormalCharge(),
                    *m.GetConformer().GetAtomPosition(i),
                ]
                == src,
                "SDF coordinates",
            )
            atom.SetIntProp("row", i + 1)
        result[name] = row, Chem.RemoveHs(m)
    return result


def roles(row):
    heavy = [i for i, a in enumerate(row["atoms"], 1) if a[0] != 1]
    rows = ZV5 if row["id"] == "ZV5" else heavy
    require(sorted(rows) == heavy, "heavy role bijection")
    return {n: i for i, n in enumerate(rows, 1)}


def rank(center, ligand, at, adj):
    # Distinguish immediate neighbours by atomic number and then the
    # sorted next shell, counting a double-bonded oxygen twice.
    first = at[ligand][0]
    second = sorted(
        (at[i][0] for i, t in adj[ligand].items() if i != center for _ in range(t)),
        reverse=True,
    )
    result = (first, second)
    if first != 6 or second != [8, 1, 1]:
        return result
    # The only unresolved pair is two -CH2-O- arms on the second scaffold.
    # Both continue along an unbranched heavy path to O-CH2-CH2-X.
    path = [center, ligand]
    for _ in range(4):
        i = path[-1]
        (n,) = [j for j in adj[i] if j != path[-2] and at[j][0] != 1]
        require(adj[i][n] == 1, "single-bond path")
        path.append(n)
    require([at[i][0] for i in path[2:5]] == [8, 6, 6], "oxygen path")
    # X is either nitrogen or a closure duplicate of the junction carbon.
    require(at[path[-1]][0] == 7 or path[-1] == center, "branch terminus")
    return result + (at[path[-1]][0],)


def reference(row, names, comp):
    rings, center, priority = PAIRS[names]
    indices = roles(row)
    at = {indices.get(i, i): a for i, a in enumerate(row["atoms"], 1)}
    require(len(at) == len(row["atoms"]), "hydrogen role collision")
    adj = {i: {} for i in at}
    orders = {}
    for a, b, t in row["bonds"]:
        i, j = indices.get(a + 1, a + 1), indices.get(b + 1, b + 1)
        require(t in (1, 2) and i != j and j not in adj[i], "bond")
        adj[i][j] = adj[j][i] = t
        if at[i][0] != 1 and at[j][0] != 1:
            orders[alkene.edge(label(i, comp), label(j, comp))] = t
    atoms = {}
    for i, (z, mass, charge, *_) in at.items():
        require(
            mass == charge == 0 and sum(adj[i].values()) == {1: 1, 6: 4, 7: 3, 8: 2}[z],
            "valence",
        )
        if z != 1:
            tag = label(i, comp)
            require(1 <= tag <= 999 and tag not in atoms, "unique map")
            atoms[tag] = [z, sum(at[k][0] == 1 for k in adj[i]), charge, mass]
    junction = rings[0][0]
    require(
        rings[1][0] == junction and set(rings[0]) & set(rings[1]) == {junction},
        "junction",
    )
    for ring in rings:
        require(
            len(set(ring)) == len(ring)
            and all(adj[i][j] == 1 for i, j in zip(ring, ring[1:] + ring[:1])),
            "ring",
        )
    reached = {junction}
    while True:
        more = {n for i in reached for n in adj[i]} - reached
        if not more:
            break
        reached.update(more)
    require(reached == set(at) and len(orders) == len(atoms) + 1, "connected bicyclic")
    require(set(priority) == set(adj[center]) and at[center][0] == 6, "priority roles")
    ranks = [rank(center, i, at, adj) for i in priority]
    require(all(x > y for x, y in zip(ranks, ranks[1:])), "priority order")
    if center != junction:
        require(
            all({n for n in adj[i] if at[n][0] != 1} == {5, 9} for i in (6, 7)),
            "equivalent spiro arms",
        )
    hand = handed([at[i][3:] for i in priority])
    require(hand == 2 - names.index(row["id"]), "source hand")
    heavy = [label(i, comp) for i in priority if at[i][0] != 1]
    site = label(center, comp)
    return Expected(
        {min(atoms): (atoms, orders, {})},
        {site: heavy},
        {site: hand},
        (names, hand),
        False,
    )


def draw(row, m, comp, order, mirror):
    tags = roles(row)
    by_role = {tags[a.GetIntProp("row")]: a.GetIdx() for a in m.GetAtoms()}
    first = [by_role[i] for i in order]
    mol = Chem.RenumberAtoms(m, first + [v for v in by_role.values() if v not in first])
    mol.SetIntProp("_MolFileChiralFlag", 1)
    for a in mol.GetAtoms():
        a.SetAtomMapNum(label(tags[a.GetIntProp("row")], comp))
    rdDepictor.Compute2DCoords(mol, forceRDKit=True)
    if mirror:
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            x, y, z = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (-x, y, z))
    return mol


def cases(data):
    for names, (rings, _, _) in PAIRS.items():
        neighbors = tuple(i for ring in rings for i in (ring[1], ring[-1]))
        require(len(set(neighbors)) == 4, "four neighbors")
        for comp in (0, 1):
            refs = {n: reference(data[n][0], names, comp) for n in names}
            left, right = refs.values()
            require(
                left.graph == right.graph and left.priorities == right.priorities,
                "mapped pair",
            )
            for rank, order in enumerate(permutations(neighbors)):
                for a, b, mirror, v3 in product(range(2), repeat=4):
                    rxn = reactions.ChemicalReaction()
                    rxn.AddReactantTemplate(draw(*data[names[a]], comp, order, mirror))
                    rxn.AddProductTemplate(
                        draw(*data[names[b]], comp, order[::-1], mirror)
                    )
                    key = f"{names[a]}-{names[b]}-{rank:02d}-{comp}{mirror}{v3}"
                    text = reactions.ReactionToRxnBlock(rxn, False, bool(v3))
                    yield dict(id=key, rxn=text), [
                        refs[names[a]],
                        refs[names[b]],
                    ], tuple(label(i, comp) for i in order)


def check(oracle, parts, java):
    require(len(parts) == 2, "sides")
    alkene.check([e.graph for e in oracle], [[p] for p in parts])
    for e, p in zip(oracle, parts, strict=True):
        ((i, s),) = e.hands.items()
        require(p["stereo"] == [[i, s, 0, 1]], "assigned centre")
        if java:
            require(p["chirality"] == ENANTIOMER, "known enantiomer")


def reject_controls(records, capture):
    # One example per constitutional pair. The third has a non-stereogenic
    # spiro junction, even when the two equivalent arms have different maps.
    seen = set()
    count = 0
    with capture.open() as stream:
        for (row, oracle, order), obs in zip(
            records, map(json.loads, stream), strict=True
        ):
            require(row["id"] == obs["id"], "control order")
            names = oracle[0].orbit[0]
            if names in seen:
                continue
            seen.add(names)
            for path in PATHS:
                damaged = deepcopy(obs[path])
                damaged[1]["stereo"][0][1] = 3 - damaged[1]["stereo"][0][1]
                rejected(lambda: check(oracle, damaged, True), "assigned centre")
                count += 1
            for field, index, column, value, reason in (
                ("atoms", 0, 0, order[-2], "duplicate map"),
                ("atoms", 0, 2, 42, "atom identity"),
                ("atoms", 0, 4, 13, "atom identity"),
                ("bonds", 0, 2, 3, "bonds"),
                ("stereo", 0, 2, 1, "assigned centre"),
            ):
                damaged = deepcopy(obs["source"])
                damaged[1][field][index][column] = value
                rejected(lambda: check(oracle, damaged, True), reason)
                count += 1
            damaged = deepcopy(obs["source"])
            damaged[1]["chirality"] = 0x020001
            rejected(lambda: check(oracle, damaged, True), "known enantiomer")
            count += 1
            if names[0] == "A1KTO":
                damaged = deepcopy(obs["source"])
                damaged[1]["stereo"].append([label(5, 0), 1, 0, 1])
                rejected(lambda: check(oracle, damaged, True), "assigned centre")
                count += 1
    require(seen == set(PAIRS) and count == 43, "control count")
    return count


def audit(records, capture, destination):
    found = Counter()
    failures = Counter()
    classes, codes = {}, {}
    with capture.open() as stream, destination.open("w") as out:
        for (row, oracle, order), obs in zip(
            records, map(json.loads, stream), strict=True
        ):
            require(obs["id"] == row["id"], "record order")
            errors = {}
            if "error" in obs:
                errors["java"] = obs["error"]
            for path in PATHS + EXTERNAL:
                try:
                    java = path in PATHS
                    if java:
                        parts = obs[path]
                    else:
                        text = row["rxn"] if path == "input" else obs[path]
                        parts = external(text, oracle)
                    check(oracle, parts, java)
                    if path == "input":
                        for p, priority in zip(
                            parts, (order, order[::-1]), strict=True
                        ):
                            require(
                                tuple(x[0] for x in p["atoms"][:4]) == priority,
                                "neighbor permutation",
                            )
                    if path == "after":
                        require(obs["source"] == parts, "source mutation")
                    if java:
                        for side, part in zip(oracle, parts, strict=True):
                            pair(classes, codes, side.orbit, part["code"])
                    # Test both wrong hypotheses against the actual readback.
                    wrong = deepcopy(oracle)
                    ((tag, hand),) = wrong[1].hands.items()
                    wrong[1].hands[tag] = 3 - hand
                    rejected(lambda: check(wrong, parts, java), "assigned centre")
                    found[
                        (
                            "false inversion"
                            if oracle[0].hands == oracle[1].hands
                            else "false retention"
                        )
                    ] += 1
                    found[path] += 1
                except (KeyError, TypeError, ValueError, RuntimeError) as e:
                    errors[path] = f"{type(e).__name__}: {e}"
            failures.update(errors.keys())
            out.write(json.dumps(dict(id=row["id"], errors=errors)) + "\n")
    if not failures:
        require(len(classes) == len(codes) == 6, "distinct identities")
        require(
            found["false inversion"] == found["false retention"] == 12672,
            "hand controls",
        )
        found["damaged captures"] = reject_controls(records, capture)
    return dict(checks=found, classes=len(classes), failures=failures)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("development", "output", "gson", "pin"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--candidate", action="append", default=[], metavar="NAME=JAR")
    args = parser.parse_args()
    manifest = json.loads((ROOT / "reports/ccd.json").read_text())
    require(digest(args.pin) == manifest["jar"], "pin")
    builds = {"pin": args.pin}
    for spec in args.candidate:
        name, path = spec.split("=", 1)
        require(
            name.isalnum() and name not in {*builds, "input", "expected", "summary"},
            "build",
        )
        builds[name] = Path(path)
    data = load(args.development, manifest)
    records = list(cases(data))
    require(
        len(records)
        == len({r["id"] for r, _, _ in records})
        == len({r["rxn"] for r, _, _ in records})
        == 2304,
        "distinct cases",
    )
    classes = {e.orbit for _, oracle, _ in records for e in oracle}
    require(len(classes) == 6, "distinct reference classes")
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    src = out / "input.jsonl"
    with src.open("w") as stream:
        for row, _, _ in records:
            stream.write(json.dumps(row) + "\n")
    expected = out / "expected.jsonl"
    write_expectations(records, classes, expected)
    probe = ROOT / "validation/differential/CyclicRxn.java"
    compiled = out / "classes"
    compiled.mkdir()
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, [args.pin, args.gson])),
            "-d",
            compiled,
            probe,
        ],
        check=True,
    )
    summary = dict(
        cases=len(records),
        input=digest(src),
        expected=digest(expected),
        script=digest(Path(__file__)),
        probe=digest(probe),
        gson=digest(args.gson),
        rdkit=rdBase.rdkitVersion,
        development={
            k: manifest["inputs"][k] for k in ("reference.jsonl", "requests.jsonl")
        },
        dependencies={
            k: digest(ROOT / "scripts" / k)
            for k in (
                "alkene_rxn.py",
                "ccd_rxn.py",
                "ccd_sketch.py",
                "cyclic_rxn.py",
                "mixed_rxn.py",
                "rdkit_rxn.py",
            )
        },
        builds={},
    )
    for name, jar in builds.items():
        library = digest(jar)
        dest = out / f"{name}.jsonl"
        invoke(
            "CyclicRxn",
            os.pathsep.join(map(str, [compiled, jar, args.gson])),
            src,
            dest,
        )
        report = audit(records, dest, out / f"{name}.audit.jsonl")
        require(digest(jar) == library, "library changed")
        summary["builds"][name] = dict(jar=library, capture=digest(dest), **report)
        print(name, report, flush=True)
    (out / "summary.json").write_text(
        json.dumps(summary, sort_keys=True, indent=2) + "\n"
    )
    if any(r["failures"] for r in summary["builds"].values()):
        raise SystemExit("differences retained in audit files")


if __name__ == "__main__":
    main()
