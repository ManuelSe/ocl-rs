"""Mapped changes at two ring stereocentres and unmapped symmetry classes in RXN."""

import argparse
from collections import Counter
from copy import deepcopy
from dataclasses import dataclass
from itertools import product
import json
import os
from pathlib import Path
import subprocess

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions as reactions, rdDepictor

import alkene_rxn as alkene
from ccd_rxn import ROOT, PATHS, digest, handed, require
from mixed_rxn import label, confirm_priorities
from rdkit_rxn import invoke

# One-based projection rows. Two centres, each followed by its ligands
# in decreasing priority. Recheck this order directly from the graph.
SITES = {
    "17Y": ((2, 1, 6, 3, 9), (6, 7, 2, 5, 16)),
    "3ZQ": ((2, 8, 3, 1, 11), (3, 7, 2, 4, 12)),
    "40O": ((2, 8, 3, 1, 11), (3, 7, 2, 4, 12)),
    "4DX": ((2, 7, 3, 1, 12), (7, 8, 2, 6, 21)),
    "6VV": ((2, 1, 6, 3, 9), (6, 7, 2, 5, 16)),
    "A1KDR": ((1, 7, 6, 2, 9), (6, 8, 1, 5, 18)),
    "DNH": ((3, 7, 4, 5, 13), (4, 8, 3, 6, 14)),
    "IJ8": ((1, 5, 4, 2, 8), (4, 7, 1, 3, 13)),
    "KFW": ((3, 1, 7, 2, 13), (7, 9, 3, 6, 20)),
    "PA3": ((2, 3, 1, 4, 11), (5, 6, 7, 4, 15)),
    "W2J": ((1, 7, 3, 2, 10), (6, 5, 9, 3, 19)),
    "XIF": ((3, 4, 5, 2, 12), (5, 6, 3, 7, 14)),
}
MESO = 0x020001
ENANTIOMER = 0x040000
EXTERNAL = ["input", "rxn2", "rxn3"]


@dataclass
class Expected:
    graph: dict
    priorities: dict
    hands: dict
    orbit: tuple
    meso: bool


def cycle(adj):
    # Remove pendant branches until only the unique simple ring remains.
    core = {i: set(edges) for i, edges in adj.items()}
    while any(len(edges) == 1 for edges in core.values()):
        i = next(i for i, edges in core.items() if len(edges) == 1)
        (j,) = core.pop(i)
        core[j].remove(i)
    require(
        len(core) in (5, 6) and all(len(s) == 2 for s in core.values()), "simple ring"
    )
    ring = [min(core)]
    while len(ring) < len(core):
        options = core[ring[-1]] - set(ring)
        require(options, "disconnected cycles")
        ring.append(min(options))
    require(ring[0] in core[ring[-1]], "open ring")
    return ring


def identity(z, adj, ring, hands):
    # For this series a stereocentre's ranking is constitutionally unique.
    # Every isomorphism thus preserves its R/S label. Off-ring trees have
    # no stereocentres and can be compared as unordered rooted trees.
    def tree(i, parent):
        branches = [tree(j, i) for j in adj[i] if j != parent and j not in ring]
        return z[i], hands.get(i, 0), tuple(sorted(branches))

    word = tuple(tree(i, None) for i in ring)
    return min(w[k:] + w[:k] for w in (word, word[::-1]) for k in range(len(ring)))


def reference(row, comp, change):
    atoms = dict(enumerate(row["atoms"], 1))
    z = {i: a[0] for i, a in atoms.items()}
    adj = {i: set() for i in atoms}
    orders = {}
    for u, v, t in row["bonds"]:
        i, j = u + 1, v + 1
        require(i != j and j not in adj[i] and t == 1, "single bond")
        adj[i].add(j)
        adj[j].add(i)
        if z[i] != 1 and z[j] != 1:
            orders[alkene.edge(label(i, comp), label(j, comp))] = 1
    ring = cycle(adj)
    identities = {}
    for i, (n, mass, charge, *xyz) in atoms.items():
        require(
            mass == charge == 0 and len(adj[i]) == {1: 1, 6: 4, 7: 3, 8: 2, 17: 1}[n],
            "valence",
        )
        if n != 1:
            tag = label(i, comp)
            require(1 <= tag <= 999 and tag not in identities, "map")
            identities[tag] = [n, sum(z[j] == 1 for j in adj[i]), charge, mass]
    priorities, hands = {}, {}
    for (i, *ligands), invert in zip(SITES[row["id"]], change, strict=True):
        require(
            i in ring and z[i] == 6 and set(ligands) == adj[i] and z[ligands[-1]] == 1,
            "site",
        )
        ranks = [
            (z[j], sorted((z[v] for v in adj[j] if v != i), reverse=True))
            for j in ligands
        ]
        require(all(x > y for x, y in zip(ranks, ranks[1:])), "priority shells")
        priorities[label(i, comp)] = [label(j, comp) for j in ligands[:-1]]
        sign = handed([atoms[j][3:] for j in ligands])
        hands[i] = 3 - sign if invert else sign
    key = identity(z, adj, ring, hands)
    reflected = identity(z, adj, ring, {i: 3 - h for i, h in hands.items()})
    return Expected(
        {min(identities): (identities, orders, {})},
        priorities,
        {label(i, comp): v for i, v in hands.items()},
        key,
        key == reflected,
    )


def inputs(folder, manifest):
    def selected(name):
        path = folder / name
        require(digest(path) == manifest["inputs"][name], "development projection")
        with path.open() as stream:
            return {r["id"]: r for r in map(json.loads, stream) if r["id"] in SITES}

    data, records = selected("reference.jsonl"), selected("requests.jsonl")
    require(data.keys() == records.keys() == SITES.keys(), "missing record")
    for name, row in data.items():
        m = Chem.MolFromMolBlock(records[name]["mol"], removeHs=False)
        require(
            m is not None
            and m.GetConformer().Is3D()
            and m.GetIntProp("_MolFileChiralFlag") == 1,
            "3D source",
        )
        for i, (a, src) in enumerate(zip(m.GetAtoms(), row["atoms"], strict=True)):
            require(
                [
                    a.GetAtomicNum(),
                    a.GetIsotope(),
                    a.GetFormalCharge(),
                    *m.GetConformer().GetAtomPosition(i),
                ]
                == src,
                "projection",
            )
            a.SetIntProp("row", i + 1)
        yield row, Chem.RemoveHs(m)


def draw(molecule, name, comp, reverse, mirror, change):
    m = Chem.Mol(molecule)
    if reverse:
        m = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
        m.SetIntProp("_MolFileChiralFlag", 1)
    targets = {
        site[0] for site, invert in zip(SITES[name], change, strict=True) if invert
    }
    for a in m.GetAtoms():
        i = a.GetIntProp("row")
        a.SetAtomMapNum(label(i, comp))
        if i in targets:
            require(a.InvertChirality(), "missing stereo")
            targets.remove(i)
    require(not targets, "missing target")
    rdDepictor.Compute2DCoords(m, forceRDKit=True)
    if mirror:
        conf = m.GetConformer()
        for i in range(m.GetNumAtoms()):
            x, y, z = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (-x, y, z))
    return m


def cases(folder, manifest):
    for row, m in inputs(folder, manifest):
        name = row["id"]
        for flags in product(range(2), repeat=8):
            a, b, c, d, comp, swap, mirror, v3 = flags
            rxn = reactions.ChemicalReaction()
            oracle = []
            for side, (change, add) in enumerate(
                (((a, b), rxn.AddReactantTemplate), ((c, d), rxn.AddProductTemplate))
            ):
                oracle.append(reference(row, comp, change))
                add(draw(m, name, comp, side ^ swap, mirror, change))
            key = name + "-" + "".join(map(str, flags))
            yield dict(
                id=key, rxn=reactions.ReactionToRxnBlock(rxn, False, bool(v3))
            ), oracle, (a ^ c, b ^ d)


def external(text, oracle):
    rxn = reactions.ReactionFromRxnBlock(
        text, sanitize=True, removeHs=False, strictParsing=True
    )
    require(rxn is not None and rxn.GetNumAgentTemplates() == 0, "external parse")
    result = []
    for parts, expected in zip(
        (rxn.GetReactants(), rxn.GetProducts()), oracle, strict=True
    ):
        (mol,) = parts
        graph = alkene.external_part(mol, expected.graph)
        absolute = (
            mol.HasProp("_MolFileChiralFlag")
            and mol.GetIntProp("_MolFileChiralFlag") == 1
        )
        groups = set()
        for group in mol.GetStereoGroups():
            require(
                group.GetGroupType() == Chem.StereoGroupType.STEREO_ABSOLUTE,
                "relative stereo",
            )
            groups.update(a.GetAtomMapNum() for a in group.GetAtoms())
        require(absolute or groups == set(expected.hands), "unassigned stereo")
        require(groups <= set(expected.hands), "foreign stereo centre")
        hands = {}
        for a in mol.GetAtoms():
            if a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
                continue
            tag = a.GetAtomMapNum()
            order = expected.priorities[tag]
            neighbors = [n.GetAtomMapNum() for n in a.GetNeighbors()]
            require(sorted(order) == sorted(neighbors), "external ligands")
            # Implicit H is last in both orders.
            indices = [order.index(n) for n in neighbors]
            swaps = sum(x > y for i, x in enumerate(indices) for y in indices[i + 1 :])
            sign = {
                Chem.ChiralType.CHI_TETRAHEDRAL_CW: 1,
                Chem.ChiralType.CHI_TETRAHEDRAL_CCW: 2,
            }[a.GetChiralTag()]
            hands[tag] = 3 - sign if swaps % 2 else sign
        confirm_priorities(mol, hands, graph)
        graph["stereo"] = [[k, v, 0, 1] for k, v in hands.items()]
        result.append(graph)
    return result


def check(oracle, parts, java):
    require(len(parts) == 2, "sides")
    alkene.check([e.graph for e in oracle], [[g] for g in parts])
    for expected, part in zip(oracle, parts, strict=True):
        require(
            all(group == 0 and center == 1 for _, _, group, center in part["stereo"]),
            "absolute centre",
        )
        hands = {k: s for k, s, _, _ in part["stereo"]}
        require(
            len(part["stereo"]) == 2 and hands == expected.hands, "mapped configuration"
        )
        if java:
            require(
                part["chirality"] == (MESO if expected.meso else ENANTIOMER),
                "molecular chirality",
            )


def pair(orbits, codes, orbit, code):
    require(isinstance(code, str) and code, "empty IDCode")
    require(orbits.get(orbit, code) == code, "split orbit")
    require(codes.get(code, orbit) == orbit, "merged orbits")
    orbits[orbit] = code
    codes[code] = orbit


def rejected(action, reason):
    try:
        action()
    except ValueError as e:
        require(str(e) == reason, "unexpected failure " + str(e))
    else:
        raise AssertionError("accepted " + reason)


def controls(records, path):
    with path.open() as source:
        first = json.loads(next(source))
    row, oracle, _ = records[0]
    require(
        first["id"] == row["id"] == "17Y-00000000" and all(e.meso for e in oracle),
        "control fixture",
    )
    # Same unmapped meso molecule, wrong configurations for both maps.
    swapped = deepcopy(first["source"])
    for site in swapped[1]["stereo"]:
        site[1] = 3 - site[1]
    rejected(lambda: check(oracle, swapped, True), "mapped configuration")
    count = 1
    for key in PATHS:
        for site in range(2):
            mutated = deepcopy(first[key])
            atom = mutated[1]["stereo"][site]
            atom[1] = 3 - atom[1]
            rejected(lambda: check(oracle, mutated, True), "mapped configuration")
            count += 1
    for field, index, column, value, reason in [
        ("atoms", 0, 0, first["source"][1]["atoms"][1][0], "duplicate map"),
        ("atoms", 0, 2, 99, "atom identity"),
        ("atoms", 0, 7, 1, "out of plane"),
        ("bonds", 0, 2, 2, "bonds"),
        ("bonds", 0, 3, 1, "E/Z"),
        ("stereo", 0, 2, 1, "absolute centre"),
    ]:
        mutated = deepcopy(first["source"])
        mutated[1][field][index][column] = value
        rejected(lambda: check(oracle, mutated, True), reason)
        count += 1
    mutated = deepcopy(first["source"])
    mutated[1]["chirality"] = ENANTIOMER
    rejected(lambda: check(oracle, mutated, True), "molecular chirality")
    orbits, codes = {}, {}
    key = oracle[0].orbit
    pair(orbits, codes, key, "a")
    rejected(lambda: pair(orbits, codes, key, "b"), "split orbit")
    rejected(lambda: pair(orbits, codes, (), "a"), "merged orbits")
    return count + 3


def audit(records, path, dest):
    counts, failures = Counter(), Counter()
    orbits, codes = {}, {}
    with path.open() as source, dest.open("w") as out:
        for (row, oracle, changes), obs in zip(
            records, map(json.loads, source), strict=True
        ):
            require(row["id"] == obs["id"], "record order")
            errors = {}
            if "error" in obs:
                errors["java"] = obs["error"]
            for key in PATHS + EXTERNAL:
                try:
                    is_java = key in PATHS
                    if is_java:
                        parts = obs[key]
                    else:
                        parts = external(
                            row["rxn"] if key == "input" else obs[key], oracle
                        )
                    check(oracle, parts, is_java)
                    if key == "after":
                        require(parts == obs["source"], "source mutation")
                    if is_java:
                        for side, part in zip(oracle, parts, strict=True):
                            pair(orbits, codes, side.orbit, part["code"])
                    # Perturb one mapped assignment at a time. Even the two
                    # symmetry-related centres must each retain their own map.
                    for tag, changed in zip(oracle[1].hands, changes, strict=True):
                        if changed:
                            mutant = deepcopy(oracle)
                            mutant[1].hands[tag] = oracle[0].hands[tag]
                            rejected(
                                lambda: check(mutant, parts, is_java),
                                "mapped configuration",
                            )
                            counts["false retention"] += 1
                    counts[key] += 1
                except (ValueError, KeyError, TypeError, RuntimeError) as e:
                    errors[key] = f"{type(e).__name__}: {e}"
            failures.update(errors.keys())
            out.write(json.dumps(dict(id=row["id"], errors=errors)) + "\n")
    if not failures:
        require(len(codes) == len(orbits) == 36, "identity classes")
        require(counts["false retention"] == len(records) * 11, "retention controls")
        counts["capture controls"] = controls(records, path)
    return dict(checks=counts, failures=failures, classes=len(codes))


def wire_controls(records, path):
    # With the other drawing flags fixed, substitute a valid reaction with
    # the same reactant and a different product assignment. Both exchanges
    # remain detectable even when the product has the same unmapped IDCode.
    baselines = {
        (row["id"].split("-")[0], row["id"][-8:-6], row["id"][-1]): oracle
        for row, oracle, changes in records
        if not any(changes) and row["id"][-4:-1] == "000"
    }
    counts = Counter()
    with path.open() as source:
        for (row, oracle, changes), obs in zip(
            records, map(json.loads, source), strict=True
        ):
            require(row["id"] == obs["id"], "substitution order")
            name, flags = row["id"].split("-")
            if flags[4:7] != "000" or not any(changes):
                continue
            expected = baselines[name, flags[:2], flags[-1]]
            require(
                expected[0] == oracle[0] and expected[0] == expected[1],
                "fixed reactant",
            )
            same = expected[1].orbit == oracle[1].orbit
            require(same == (expected[1].meso and all(changes)), "exchange symmetry")
            for key in EXTERNAL:
                text = row["rxn"] if key == "input" else obs[key]
                parts = external(text, expected)
                rejected(lambda: check(expected, parts, False), "mapped configuration")
                counts["same class" if same else "different class"] += 1
    require(counts == {"same class": 72, "different class": 792}, "wire controls")
    return counts


def write_expectations(records, orbits, path):
    # The ordinal only identifies an equivalence class within this fixed series.
    # No IDCode or other observation from a tested build contributes to it.
    indices = {orbit: i for i, orbit in enumerate(sorted(orbits))}
    with path.open("w") as stream:
        for row, oracle, _ in records:
            sides = []
            for e in oracle:
                ((identities, bonds, _),) = e.graph.values()
                sides.append(
                    dict(
                        atoms=identities,
                        bonds=sorted([i, j, t] for (i, j), t in bonds.items()),
                        ligands=e.priorities,
                        assignments=e.hands,
                        identity=indices[e.orbit],
                        meso=e.meso,
                    )
                )
            stream.write(
                json.dumps(dict(id=row["id"], sides=sides), sort_keys=True) + "\n"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("development", "output", "gson", "pin"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--candidate", action="append", default=[], metavar="NAME=JAR")
    args = parser.parse_args()
    builds = {"pin": args.pin}
    manifest = json.loads((ROOT / "reports/ccd.json").read_text())
    require(digest(args.pin) == manifest["jar"], "pin")
    for spec in args.candidate:
        name, path = spec.split("=", 1)
        require(
            name.isalnum() and name not in {*builds, "input", "summary", "expected"},
            "build name",
        )
        builds[name] = Path(path)
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    records = list(cases(args.development, manifest))
    require(
        len(records)
        == len({r["id"] for r, _, _ in records})
        == len({r["rxn"] for r, _, _ in records})
        == 3072,
        "unique records",
    )
    require(
        Counter(c for _, _, c in records)
        == {c: 768 for c in product(range(2), repeat=2)},
        "transitions",
    )
    orbits = {e.orbit for _, oracle, _ in records for e in oracle}
    meso = {e.orbit for _, oracle, _ in records for e in oracle if e.meso}
    require(len(orbits) == 36 and len(meso) == 4, "unmapped classes")
    expected = out / "expected.jsonl"
    write_expectations(records, orbits, expected)
    src = out / "input.jsonl"
    with src.open("w") as stream:
        for row, _, _ in records:
            stream.write(json.dumps(row) + "\n")
    classes = out / "classes"
    classes.mkdir()
    probe = ROOT / "validation/differential/CyclicRxn.java"
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, [args.pin, args.gson])),
            "-d",
            classes,
            probe,
        ],
        check=True,
    )
    summary = dict(
        cases=len(records),
        input=digest(src),
        expected=digest(expected),
        development={
            k: manifest["inputs"][k] for k in ("reference.jsonl", "requests.jsonl")
        },
        dependencies={
            name: digest(ROOT / "scripts" / name)
            for name in (
                "alkene_rxn.py",
                "ccd_rxn.py",
                "ccd_sketch.py",
                "mixed_rxn.py",
                "rdkit_rxn.py",
            )
        },
        probe=digest(probe),
        script=digest(Path(__file__)),
        rdkit=rdBase.rdkitVersion,
        gson=digest(args.gson),
        builds={},
    )
    for name, jar in builds.items():
        library = digest(jar)
        cp = os.pathsep.join(map(str, [classes, jar, args.gson]))
        dest = out / f"{name}.jsonl"
        invoke("CyclicRxn", cp, src, dest)
        report = audit(records, dest, out / f"{name}.audit.jsonl")
        if not report["failures"]:
            report["substitutions"] = wire_controls(records, dest)
        require(digest(jar) == library, "library changed")
        summary["builds"][name] = dict(jar=library, capture=digest(dest), **report)
        print(name, report, flush=True)
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    if any(r["failures"] for r in summary["builds"].values()):
        raise SystemExit("differences retained in audit files")


if __name__ == "__main__":
    main()
