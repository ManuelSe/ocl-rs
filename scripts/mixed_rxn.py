"""Check tetrahedral and double bond stereo independently in the same mapped RXN participant."""

import argparse
from collections import Counter
from copy import deepcopy
from itertools import product
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions as reactions, rdDepictor, rdCIPLabeler

import alkene_rxn as alkene
from ccd_rxn import PATHS, ROOT, digest, handed, require
from rdkit_rxn import invoke, mapped

# One-based CCD rows. Center and four ligands in descending priority, then
# alkene with its higher-priority substituents. The H vertex in 3D becomes a count in 2D.
ROLES = {
    "39Y": ((6, 5, 8, 7, 14), (2, 3, 4, 5)),
    "A1EAJ": ((3, 7, 4, 2, 11), (6, 1, 2, 3)),
    "AMB": ((9, 8, 5, 1, 18), (9, 1, 2, 3)),
    "F7V": ((2, 1, 3, 5, 12), (5, 6, 7, 8)),
    "HNE": ((4, 10, 3, 5, 14), (1, 2, 3, 4)),
    "UZA": ((2, 1, 3, 12, 5), (7, 8, 9, 10)),
}


def label(row, complement):
    return mapped(1 + 41 * (row - 1), complement)


def reference(row, comp):
    tetra, site = ROLES[row["id"]]
    atoms = {i: a for i, a in enumerate(row["atoms"], 1)}
    points = {i: a[3:] for i, a in atoms.items()}
    orders, valence, h = {}, Counter(), Counter()
    neighbors = set()
    for u, v, order in row["bonds"]:
        i, j = u + 1, v + 1
        require(order in (1, 2), "bond order")
        if i == tetra[0] or j == tetra[0]:
            neighbors.add(j if i == tetra[0] else i)
        valence[i] += order
        valence[j] += order
        if atoms[i][0] == 1 or atoms[j][0] == 1:
            require(order == 1 and atoms[i][0] != atoms[j][0], "H bond")
            h[j if atoms[i][0] == 1 else i] += 1
        else:
            orders[alkene.edge(label(i, comp), label(j, comp))] = order
    identities = {}
    for i, (z, charge, mass, *xyz) in atoms.items():
        require(
            charge == mass == 0 and valence[i] == {1: 1, 6: 4, 7: 3, 8: 2}[z], "atom"
        )
        if z != 1:
            key = label(i, comp)
            require(1 <= key <= 999 and key not in identities, "map range")
            identities[key] = [z, h[i], charge, mass]
    require(len(orders) + 1 == len(identities), "acyclic")
    require(neighbors == set(tetra[1:]), "priority rows")
    center = tetra[0]
    ligands = [label(i, comp) for i in tetra[1:] if atoms[i][0] != 1]
    require(len(ligands) + h[center] == 4, "center H")
    key = label(center, comp)
    require(all(orders[alkene.edge(key, n)] == 1 for n in ligands), "center neighbors")
    axis = tuple(label(i, comp) for i in site)
    require(
        [orders[alkene.edge(i, j)] for i, j in zip(axis, axis[1:])] == [1, 2, 1],
        "alkene",
    )
    return (
        (identities, orders, {axis: alkene.geometry(points, site)}),
        key,
        ligands,
        handed([points[i] for i in tetra[1:]]),
    )


def inputs(folder, manifest):
    for name in ("reference.jsonl", "requests.jsonl"):
        require(digest(folder / name) == manifest["inputs"][name], "CCD " + name)

    def selected(name):
        with (folder / name).open() as stream:
            return {r["id"]: r for r in map(json.loads, stream) if r["id"] in ROLES}

    data = selected("reference.jsonl")
    records = selected("requests.jsonl")
    require(data.keys() == records.keys() == ROLES.keys(), "development inputs")
    for name, row in data.items():
        m = Chem.MolFromMolBlock(records[name]["mol"], removeHs=False)
        require(m is not None and m.GetConformer().Is3D(), "3D reference")
        require(m.GetIntProp("_MolFileChiralFlag") == 1, "chiral input")
        for i, (a, source) in enumerate(zip(m.GetAtoms(), row["atoms"], strict=True)):
            require(
                [
                    a.GetAtomicNum(),
                    a.GetFormalCharge(),
                    a.GetIsotope(),
                    *m.GetConformer().GetAtomPosition(i),
                ]
                == source,
                "SDF coordinates",
            )
            a.SetIntProp("row", i + 1)
        yield row, Chem.RemoveHs(m)


def draw(molecule, name, comp, reverse, mirror, change):
    mol = Chem.Mol(molecule)
    if reverse:
        mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
        mol.SetIntProp("_MolFileChiralFlag", 1)
    positions = {}
    for a in mol.GetAtoms():
        i = a.GetIntProp("row")
        positions[i] = a.GetIdx()
        a.SetAtomMapNum(label(i, comp))
    tetra, (_, i, j, _) = ROLES[name]
    if change[0]:
        require(mol.GetAtomWithIdx(positions[tetra[0]]).InvertChirality(), "inversion")
    if change[1]:
        bond = mol.GetBondBetweenAtoms(positions[i], positions[j])
        tags = Chem.BondStereo
        bond.SetStereo(
            {tags.STEREOE: tags.STEREOZ, tags.STEREOZ: tags.STEREOE}[bond.GetStereo()]
        )
    rdDepictor.Compute2DCoords(mol, forceRDKit=True)
    if mirror:
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            x, y, z = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (-x, y, z))
    return mol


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
                add(draw(m, name, comp, side ^ swap, mirror, change))
                graph, center, ligands, hand = reference(row, comp)
                if change[0]:
                    hand = 3 - hand
                if change[1]:
                    sites = graph[2]
                    (axis,) = sites
                    sites[axis] = 3 - sites[axis]
                oracle.append(({min(graph[0]): graph}, center, ligands, hand))
            key = name + "-" + "".join(map(str, flags))
            text = reactions.ReactionToRxnBlock(rxn, False, bool(v3))
            yield dict(id=key, rxn=text), oracle, (a ^ c, b ^ d)


def confirm_priorities(mol, hands, graph):
    # Reassign after removing all map numbers. Keep the public input untouched.
    copy = Chem.Mol(mol)
    tags = [a.GetAtomMapNum() for a in copy.GetAtoms()]
    for a in copy.GetAtoms():
        a.SetAtomMapNum(0)
        a.ClearProp("_CIPCode")
    for bond in copy.GetBonds():
        bond.ClearProp("_CIPCode")
    rdCIPLabeler.AssignCIPLabels(copy)
    atoms = {
        tags[a.GetIdx()]: a.GetProp("_CIPCode")
        for a in copy.GetAtoms()
        if a.HasProp("_CIPCode")
    }
    bonds = {
        alkene.edge(tags[b.GetBeginAtomIdx()], tags[b.GetEndAtomIdx()]): b.GetProp(
            "_CIPCode"
        )
        for b in copy.GetBonds()
        if b.HasProp("_CIPCode")
    }
    require(atoms == {i: {1: "R", 2: "S"}[t] for i, t in hands.items()}, "priority R/S")
    require(
        bonds
        == {
            alkene.edge(i, j): {1: "E", 2: "Z"}[t] for i, j, _, t in graph["bonds"] if t
        },
        "priority E/Z",
    )


def external(text, oracle):
    rxn = reactions.ReactionFromRxnBlock(
        text, sanitize=True, removeHs=False, strictParsing=True
    )
    require(rxn is not None and rxn.GetNumAgentTemplates() == 0, "external parse")
    values = []
    for parts, (expected, center, ligands, _) in zip(
        (rxn.GetReactants(), rxn.GetProducts()), oracle, strict=True
    ):
        (mol,) = parts
        graph = alkene.external_part(mol, expected)
        chiral = (
            mol.HasProp("_MolFileChiralFlag")
            and mol.GetIntProp("_MolFileChiralFlag") == 1
        )
        for group in mol.GetStereoGroups():
            require(
                group.GetGroupType() == Chem.StereoGroupType.STEREO_ABSOLUTE,
                "relative stereo",
            )
            require(
                [a.GetAtomMapNum() for a in group.GetAtoms()] == [center],
                "absolute group",
            )
            chiral = True
        require(chiral, "absolute stereo")
        hands = {}
        for a in mol.GetAtoms():
            if a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
                continue
            n = a.GetAtomMapNum()
            neighbors = [v.GetAtomMapNum() for v in a.GetNeighbors()]
            require(n == center and sorted(neighbors) == sorted(ligands), "ligands")
            # When a non-vertex H is present it comes last in both orders.
            order = [ligands.index(v) for v in neighbors]
            swaps = sum(x > y for i, x in enumerate(order) for y in order[i + 1 :])
            tag = {
                Chem.ChiralType.CHI_TETRAHEDRAL_CW: 1,
                Chem.ChiralType.CHI_TETRAHEDRAL_CCW: 2,
            }[a.GetChiralTag()]
            hands[n] = 3 - tag if swaps % 2 else tag
        confirm_priorities(mol, hands, graph)
        values.append((graph, hands))
    return values


def java(bonds, atoms):
    values = []
    for (graph,), (part,) in zip(bonds, atoms, strict=True):
        # Independent Java processes must be looking at the same atoms and edges.
        rows = [
            [a["map"], a["element"], a["implicit"], a["charge"], a["mass"], *a["xyz"]]
            for a in part
        ]
        require(rows == graph["atoms"], "JVM atom disagreement")
        edges = sorted((a["map"], b, t) for a in part for b, t in a["edges"])
        require(
            edges
            == sorted(
                (u, v, t) for i, j, t, _ in graph["bonds"] for u, v in ((i, j), (j, i))
            ),
            "JVM bond disagreement",
        )
        require(all(a["explicit"] == 0 and a["group"] == 0 for a in part), "H or ESR")
        values.append((graph, {a["map"]: a["cip"] for a in part if a["cip"]}))
    return values


def check(oracle, values):
    alkene.check([side[0] for side in oracle], [[g] for g, _ in values])
    for (_, center, _, hand), (_, hands) in zip(oracle, values, strict=True):
        require(hands == {center: hand}, "R/S")


def negative(oracle, values, changes):
    # A false retention hypothesis for one site must fail even if the other changed.
    for i, cause in enumerate(("R/S", "E/Z")):
        if changes[i]:
            fake = [oracle[0], list(oracle[1])]
            slot = 3 if i == 0 else 0
            fake[1][slot] = oracle[0][slot]
            try:
                check(fake, values)
            except ValueError as e:
                require(str(e) == cause, "wrong rejection")
            else:
                raise AssertionError("accepted retention of " + cause)


def audit(records, bonds, atoms, dest):
    counts = Counter()
    with bonds.open() as b, atoms.open() as a, dest.open("w") as out:
        for (row, oracle, changes), g, h in zip(
            records, map(json.loads, b), map(json.loads, a), strict=True
        ):
            require(row["id"] == g["id"] == h["id"], "record order")
            errors = {}
            for key in PATHS + ["input", "rxn2", "rxn3"]:
                try:
                    if key in PATHS:
                        v = java(g[key], h[key])
                    else:
                        v = external(row["rxn"] if key == "input" else g[key], oracle)
                    check(oracle, v)
                    negative(oracle, v, changes)
                except Exception as e:
                    errors[key] = f"{type(e).__name__}: {e}"
            for key, obs in (("bonds", g), ("atoms", h)):
                if "error" in obs:
                    errors[key] = obs["error"]
            counts.update(errors.keys())
            out.write(json.dumps(dict(id=row["id"], errors=errors)) + "\n")
    return dict(counts)


def capture_controls(case, out):
    # Each Java path has a separate copy of the source and product. Damage
    # one product on one path while leaving both structures on all others intact.
    with (out / "pin.AlkeneRxn.jsonl").open() as b, (
        out / "pin.CcdRxn.jsonl"
    ).open() as a:
        raw = json.loads(b.readline()), json.loads(a.readline())
    with TemporaryDirectory() as folder:
        bonds, atoms, dest = [
            Path(folder) / name for name in ("bonds", "atoms", "result")
        ]

        def reject(g, h, key, reason):
            bonds.write_text(json.dumps(g) + "\n")
            atoms.write_text(json.dumps(h) + "\n")
            require(audit([case], bonds, atoms, dest) == {key: 1}, "path isolation")
            require(
                json.loads(dest.read_text())["errors"]
                == {key: "ValueError: " + reason},
                "control reason",
            )

        for key, reason in product(PATHS, ("R/S", "E/Z")):
            g, h = deepcopy(raw)
            if reason == "R/S":
                (a,) = [a for a in h[key][1][0] if a["cip"]]
                a["cip"] = 3 - a["cip"]
            else:
                (b,) = [b for b in g[key][1][0]["bonds"] if b[3]]
                b[3] = 3 - b[3]
            reject(g, h, key, reason)
        for field, reason in (
            ("group", "H or ESR"),
            ("explicit", "H or ESR"),
            ("map", "JVM atom disagreement"),
            ("implicit", "JVM atom disagreement"),
        ):
            g, h = deepcopy(raw)
            h["source"][1][0][0][field] += 1
            reject(g, h, "source", reason)
        g, h = deepcopy(raw)
        h["source"][1][0][0]["edges"][0][1] += 1
        reject(g, h, "source", "JVM bond disagreement")
        for i in (0, 1):
            for damaged in ([], [raw[i], raw[i]], [dict(raw[i], id="wrong")]):
                sets = [[obs] for obs in raw]
                sets[i] = damaged
                for target, rows in zip((bonds, atoms), sets, strict=True):
                    target.write_text("".join(json.dumps(r) + "\n" for r in rows))
                try:
                    audit([case], bonds, atoms, dest)
                except ValueError:
                    continue
                raise AssertionError("capture identity")


def wire_controls(records, out):
    # Feed genuine records for the opposite product configuration to each
    # external reader. Use both input versions for all six starting molecules.
    selected = {}
    with (out / "pin.AlkeneRxn.jsonl").open() as stream:
        for (row, oracle, _), g in zip(records, map(json.loads, stream), strict=True):
            name, flags = row["id"].split("-")
            if flags[:7] in ("0000000", "0010000", "0001000"):
                selected[name, flags[:7], int(flags[-1])] = (
                    oracle,
                    (row["rxn"], g["rxn2"], g["rxn3"]),
                )
    for name, version in product(ROLES, range(2)):
        original, _ = selected[name, "0000000", version]
        for key, reason in (("0010000", "R/S"), ("0001000", "E/Z")):
            _, wires = selected[name, key, version]
            for text in wires:
                altered = external(text, original)
                try:
                    check(original, altered)
                except ValueError as e:
                    require(str(e) == reason, "wrong record rejection")
                else:
                    raise AssertionError("accepted opposite product")


def main():
    parser = argparse.ArgumentParser()
    for name in ("development", "output", "gson", "pin"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--candidate", action="append", default=[])
    args = parser.parse_args()
    builds = {"pin": args.pin}
    manifest = json.loads((ROOT / "reports/ccd.json").read_text())
    require(digest(args.pin) == manifest["jar"], "pin")
    for spec in args.candidate:
        k, path = spec.split("=", 1)
        require(k.isalnum() and k not in builds, "build")
        builds[k] = Path(path)
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    records = list(cases(args.development, manifest))
    require(
        len(records)
        == len({r["id"] for r, _, _ in records})
        == len({r["rxn"] for r, _, _ in records})
        == 1536,
        "distinct inputs",
    )
    require(
        Counter(c for _, _, c in records)
        == {k: 384 for k in product(range(2), repeat=2)},
        "transitions",
    )
    src = out / "input.jsonl"
    with src.open("w") as stream:
        for row, _, _ in records:
            stream.write(json.dumps(row) + "\n")
    classes = out / "classes"
    classes.mkdir()
    probes = ["AlkeneRxn", "CcdRxn"]
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, [args.pin, args.gson])),
            "-d",
            classes,
            *[ROOT / f"validation/differential/{name}.java" for name in probes],
        ],
        check=True,
    )
    summary = dict(
        input=digest(src),
        cases=len(records),
        gson=digest(args.gson),
        rdkit=rdBase.rdkitVersion,
        builds={},
    )
    for k, jar in builds.items():
        cp = os.pathsep.join(map(str, [classes, jar, args.gson]))
        paths = []
        for probe in probes:
            dest = out / f"{k}.{probe}.jsonl"
            invoke(probe, cp, src, dest)
            paths.append(dest)
        failures = audit(records, *paths, out / f"{k}.audit.jsonl")
        summary["builds"][k] = dict(
            jar=digest(jar),
            bonds=digest(paths[0]),
            atoms=digest(paths[1]),
            failures=failures,
        )
        print(k, failures, flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if not summary["builds"]["pin"]["failures"]:
        capture_controls(records[0], out)
        wire_controls(records, out)
    if any(b["failures"] for b in summary["builds"].values()):
        raise SystemExit("differences retained in audit files")


if __name__ == "__main__":
    main()
