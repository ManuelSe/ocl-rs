"""External 2D RXN isomerization panel on checked CCD development inputs only."""

import argparse
from collections import Counter
from copy import deepcopy
from itertools import combinations, product
import json
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions as reactions, rdDepictor

from ccd_rxn import PATHS, ROOT, digest, require
from rdkit_rxn import invoke

# (Z form, E form), with the variable alkene last in each list.
PAIRS = (("9A4", "9A7"), ("A1KD0", "A1IRB"), ("2VS", "6OH"))
# One-based heavy-atom roles. Each tuple is higher priority, left C, right C, higher priority.
SITES = (((2, 3, 4, 5),), ((4, 5, 6, 7),), ((1, 3, 4, 5), (4, 5, 6, 7)))
GROUP = {name: i for i, pair in enumerate(PAIRS) for name in pair}
E, Z = 1, 2


def label(name, ordinal, complement):
    # Carbonyl O is row 8 in A1KD0 and row 14 in A1IRB.
    if name == "A1KD0":
        ordinal = {8: 14, 14: 8}.get(ordinal, ordinal)
    raw = 1 + 300 * GROUP[name] + 13 * (ordinal - 1)
    return 1000 - raw if complement else raw


def geometry(points, site):
    """Compare projections normal to the alkene axis, for either 3D or planar points."""
    left, a, b, right = (points[k] for k in site)

    def sub(u, v):
        return [x - y for x, y in zip(u, v, strict=True)]

    def dot(u, v):
        return sum(x * y for x, y in zip(u, v, strict=True))

    axis = sub(b, a)
    require(dot(axis, axis) > 0, "short axis")

    def project(v):
        k = dot(v, axis) / dot(axis, axis)
        return sub(v, [k * x for x in axis])

    u, v = project(sub(left, a)), project(sub(right, b))
    scale = math.sqrt(dot(u, u) * dot(v, v))
    require(scale > 0 and abs(dot(u, v)) > 0.95 * scale, "ambiguous geometry")
    return E if dot(u, v) < 0 else Z


def geometry_controls():
    # Hand-drawn projections with three different choices of axis and normal.
    for a, b, u in (
        ((0, 0, 0), (2, 0, 0), (0, 1, 0)),
        ((0, 0, 0), (0, 2, 0), (0, 0, 1)),
        ((3, 3, 3), (4, 4, 4), (1, -1, 0)),
    ):
        left = [x + y for x, y in zip(a, u, strict=True)]
        for sign, expected in ((1, Z), (-1, E)):
            right = [x + sign * y for x, y in zip(b, u, strict=True)]
            points = [left, a, b, right]
            for order in ((0, 1, 2, 3), (3, 2, 1, 0)):
                require(geometry(points, order) == expected, "geometry calibration")


def edge(a, b):
    return min(a, b), max(a, b)


def reference(row, complement):
    name = row["id"]

    def tag(i):
        return label(name, i + 1, complement)

    points = {}
    valence, hydrogen, orders = Counter(), Counter(), {}
    for i, (z, charge, mass, *xyz) in enumerate(row["atoms"]):
        require(z in (1, 6, 8) and charge == mass == 0, "composition")
        if z != 1:
            points[tag(i)] = xyz
    for i, j, order in row["bonds"]:
        require(order in (1, 2), "order")
        valence[i] += order
        valence[j] += order
        if tag(i) in points and tag(j) in points:
            orders[edge(tag(i), tag(j))] = order
        else:
            require(order == 1 and (tag(i) in points) != (tag(j) in points), "H bond")
            hydrogen[i if tag(i) in points else j] += 1
    atoms = {}
    for i, (z, *_) in enumerate(row["atoms"]):
        require(valence[i] == {1: 1, 6: 4, 8: 2}[z], "valence")
        if z != 1:
            atoms[tag(i)] = [z, hydrogen[i], 0, 0]
    require(len(atoms) == len(points) == len(orders) + 1, "acyclic component")
    sites = {}
    for roles in SITES[GROUP[name]]:
        site = tuple(tag(n - 1) for n in roles)
        require(
            [orders[edge(a, b)] for a, b in zip(site, site[1:])] == [1, 2, 1], "path"
        )
        left, a, b, right = site
        require(atoms[a][:2] == [6, 1] and atoms[left][0] == 6, "left CH")
        if atoms[right][0] == 8:
            # Only the second double bond of the conjugated acid has two heavy
            # substituents on a terminus. Hydroxyl O outranks the carboxyl C.
            require(atoms[b][:2] == [6, 0] and atoms[right][1] == 1, "enol")
            require(orders[edge(b, tag(7))] == 1 and atoms[tag(7)][0] == 6, "enol C")
        else:
            require(atoms[b][:2] == [6, 1] and atoms[right][0] == 6, "right CH")
        sites[site] = geometry(points, site)
    return atoms, orders, sites


def inputs(folder, manifest):
    for name in ("reference.jsonl", "requests.jsonl"):
        require(digest(folder / name) == manifest["inputs"][name], "CCD " + name)
    with (folder / "reference.jsonl").open() as f:
        data = {r["id"]: r for r in map(json.loads, f) if r["id"] in GROUP}
    molecules = {}
    with (folder / "requests.jsonl").open() as f:
        for row in map(json.loads, f):
            name = row["id"]
            if name not in GROUP:
                continue
            mol = Chem.MolFromMolBlock(row["mol"], removeHs=False)
            require(mol is not None and mol.GetConformer().Is3D(), name)
            atoms = data[name]["atoms"]
            for i, a in enumerate(mol.GetAtoms()):
                pos = list(mol.GetConformer().GetAtomPosition(i))
                require([a.GetAtomicNum(), 0, 0, *pos] == atoms[i], "SDF coordinates")
                a.SetIntProp("row", i + 1)
            require(mol.GetNumAtoms() == len(atoms), "atom count")
            molecules[name] = Chem.RemoveHs(mol)
    require(molecules.keys() == data.keys() == GROUP.keys(), "development set")
    for left, right in PAIRS:
        for comp in (False, True):
            a, b = (reference(data[n], comp) for n in (left, right))
            require(a[:2] == b[:2] and a[2].keys() == b[2].keys(), "mapped pair")
            require(list(a[2].values()) == [E] * (len(a[2]) - 1) + [Z], "Z form")
            require(set(b[2].values()) == {E}, "E form")
    return data, molecules


def draw(mol, name, reverse, comp, mirror):
    copy = Chem.Mol(mol)
    if reverse:
        copy = Chem.RenumberAtoms(copy, list(reversed(range(mol.GetNumAtoms()))))
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(label(name, atom.GetIntProp("row"), comp))
    rdDepictor.Compute2DCoords(copy, forceRDKit=True)
    if mirror:
        conf = copy.GetConformer()
        for i in range(copy.GetNumAtoms()):
            x, y, z = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (-x, y, z))
    return copy


def records(data, molecules):
    options = list(product(range(2), repeat=2))
    for pair, lhs, rhs, v3, swap, comp, mirror in product(
        combinations(PAIRS, 2), options, options, *([range(2)] * 4)
    ):
        rxn = reactions.ChemicalReaction()
        oracle, names = [], []
        for side, (choices, add) in enumerate(
            ((lhs, rxn.AddReactantTemplate), (rhs, rxn.AddProductTemplate))
        ):
            reverse = side ^ swap
            participants = [p[k] for p, k in zip(pair, choices, strict=True)]
            names.extend(participants)
            if reverse:
                participants.reverse()
            expected = {}
            for name in participants:
                add(draw(molecules[name], name, reverse, comp, mirror))
                ref = reference(data[name], comp)
                expected[min(ref[0])] = ref
            oracle.append(expected)
        case = "-".join(names) + f"-{2+v3}-{swap}-{comp}-{mirror}"
        text = reactions.ReactionToRxnBlock(rxn, False, bool(v3))
        yield dict(id=case, rxn=text), oracle, lhs != rhs


def external_part(mol, expected):
    conf = mol.GetConformer()
    require(not conf.Is3D(), "external layout")
    atoms = [
        [
            a.GetAtomMapNum(),
            a.GetAtomicNum(),
            a.GetTotalNumHs(),
            a.GetFormalCharge(),
            a.GetIsotope(),
            *conf.GetAtomPosition(a.GetIdx()),
        ]
        for a in mol.GetAtoms()
    ]
    sites = expected[min(a[0] for a in atoms)][2]
    ligands = {edge(i, j): {i: a, j: b} for a, i, j, b in sites}
    stereo = Chem.BondStereo
    tags = {
        stereo.STEREONONE: 0,
        stereo.STEREOE: E,
        stereo.STEREOZ: Z,
        stereo.STEREOTRANS: E,
        stereo.STEREOCIS: Z,
    }
    bonds = []
    for bond in mol.GetBonds():
        i = bond.GetBeginAtom().GetAtomMapNum()
        j = bond.GetEndAtom().GetAtomMapNum()
        tag = tags[bond.GetStereo()]
        if tag:
            # Compare the relationship of the actual defining atoms to our roles.
            # Mapped RDKit neighbors need not use the same priority convention.
            sides = ligands[edge(i, j)]
            for endpoint, k in zip((i, j), bond.GetStereoAtoms(), strict=True):
                if mol.GetAtomWithIdx(k).GetAtomMapNum() != sides[endpoint]:
                    tag = 3 - tag
        bonds.append([i, j, bond.GetBondTypeAsDouble(), tag])
    return dict(atoms=atoms, bonds=bonds)


def external(text, oracle):
    rxn = reactions.ReactionFromRxnBlock(
        text, sanitize=True, removeHs=False, strictParsing=True
    )
    require(rxn is not None and rxn.GetNumAgentTemplates() == 0, "external parse")
    return [
        [external_part(mol, expected) for mol in parts]
        for expected, parts in zip(
            oracle, (rxn.GetReactants(), rxn.GetProducts()), strict=True
        )
    ]


def check(oracle, value):
    for expected, side in zip(oracle, value, strict=True):
        seen = set()
        for part in side:
            atoms = {row[0]: row[1:5] for row in part["atoms"]}
            require(len(atoms) == len(part["atoms"]), "duplicate map")
            key = min(atoms)
            require(key in expected and key not in seen, "participant")
            seen.add(key)
            identities, orders, sites = expected[key]
            require(atoms == identities, "atom identity")
            points = {row[0]: row[5:] for row in part["atoms"]}
            require(all(z == 0 for x, y, z in points.values()), "out of plane")
            bonds = {edge(i, j): order for i, j, order, _ in part["bonds"]}
            require(len(bonds) == len(part["bonds"]) and bonds == orders, "bonds")
            labels = {edge(i, j): t for i, j, _, t in part["bonds"] if t}
            require(
                labels == {edge(a, b): t for (_, a, b, _), t in sites.items()}, "E/Z"
            )
            for site, tag in sites.items():
                require(geometry(points, site) == tag, "layout")
        require(seen == set(expected), "missing participant")


def controls(oracle, value):
    check(oracle, value)
    # Start with the five-heavy-atom alcohol. Perturb the product alone.
    k = min(oracle[1])
    (site,) = oracle[1][k][2]
    for reason in (
        "atom identity",
        "duplicate map",
        "missing participant",
        "bonds",
        "absent",
        "opposite",
        "layout",
        "ambiguous geometry",
    ):
        changed = deepcopy(value)
        product_side = changed[1]
        part = next(p for p in product_side if min(a[0] for a in p["atoms"]) == k)
        atoms = {a[0]: a for a in part["atoms"]}
        bond = next(b for b in part["bonds"] if b[3])
        if reason == "atom identity":
            atoms[k][2] += 1
        elif reason == "duplicate map":
            atoms[site[0]][0] = k
        elif reason == "missing participant":
            product_side.remove(part)
        elif reason == "bonds":
            bond[2] = 1
        elif reason in ("absent", "opposite"):
            bond[3] = 0 if reason == "absent" else 3 - bond[3]
        else:
            end, last = atoms[site[2]], atoms[site[3]]
            factor = 0 if reason == "ambiguous geometry" else -1
            for i in (5, 6):
                last[i] = end[i] + factor * (last[i] - end[i])
        try:
            check(oracle, changed)
        except ValueError as error:
            wanted = "E/Z" if reason in ("absent", "opposite") else reason
            require(str(error) == wanted, "unrelated failure " + reason)
        else:
            raise AssertionError("escaped " + reason)


def audit(cases, raw, dest):
    counts = Counter()
    with raw.open() as a, dest.open("w") as stream:
        for (row, oracle, changed), obs in zip(cases, map(json.loads, a), strict=True):
            require(row["id"] == obs["id"], "case order")
            errors = {}
            if "error" in obs:
                errors["java"] = obs["error"]
                counts["java"] += 1
            for path in PATHS + ["input", "rxn2", "rxn3"]:
                try:
                    if path in PATHS:
                        value = obs[path]
                    else:
                        text = row["rxn"] if path == "input" else obs[path]
                        value = external(text, oracle)
                    check(oracle, value)
                    if changed:
                        try:
                            check([oracle[0], oracle[0]], value)
                        except ValueError as e:
                            require(str(e) == "E/Z", "unrelated inversion failure")
                        else:
                            raise AssertionError(
                                "changed product accepted as retention"
                            )
                except Exception as error:
                    errors[path] = f"{type(error).__name__}: {error}"
                    counts[path] += 1
            stream.write(json.dumps(dict(id=row["id"], errors=errors)) + "\n")
    return dict(counts)


def capture_controls(case, pin):
    # Change one product per path. All other readers must still pass.
    with pin.open() as src, TemporaryDirectory() as folder:
        obs = json.loads(src.readline())
        raw, dest = Path(folder) / "changed", Path(folder) / "audit"
        controls(case[1], obs["source"])
        for name in PATHS:
            changed = deepcopy(obs)
            bond = next(b for b in changed[name][1][0]["bonds"] if b[3])
            bond[3] = 3 - bond[3]
            raw.write_text(json.dumps(changed) + "\n")
            require(audit([case], raw, dest) == {name: 1}, "path isolation")
            require(
                json.loads(dest.read_text())["errors"] == {name: "ValueError: E/Z"},
                "wrong cause",
            )
        for name in ("rxn2", "rxn3"):
            raw.write_text(json.dumps({**obs, name: ""}) + "\n")
            require(audit([case], raw, dest) == {name: 1}, "absent export")
        for text in (
            "",
            (json.dumps(obs) + "\n") * 2,
            json.dumps(dict(obs, id="wrong")),
        ):
            raw.write_text(text)
            try:
                audit([case], raw, dest)
            except ValueError:
                continue
            raise AssertionError("missing, extra or mismatched row")


def main():
    ap = argparse.ArgumentParser()
    for name in ("development", "output", "gson", "pin"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--candidate", action="append", default=[])
    args = ap.parse_args()
    manifest = json.loads((ROOT / "reports/ccd.json").read_text())
    require(digest(args.pin) == manifest["jar"], "pin")
    builds = {"pin": args.pin}
    for spec in args.candidate:
        k, path = spec.split("=", 1)
        require(k.isalnum() and k not in {*builds, "input", "summary"}, "candidate")
        builds[k] = Path(path)
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    geometry_controls()
    cases = list(records(*inputs(args.development, manifest)))
    require(len(cases) == len({r["id"] for r, _, _ in cases}) == 768, "cases")
    require(sum(changed for _, _, changed in cases) == 576, "changes")
    sites = sum(
        len(part[2])
        for _, oracle, _ in cases
        for side in oracle
        for part in side.values()
    )
    require(sites == 4096, "site count")
    for row, oracle, _ in (cases[0], cases[8]):
        controls(oracle, external(row["rxn"], oracle))
    src = out / "input.jsonl"
    with src.open("w") as f:
        for row, _, _ in cases:
            f.write(json.dumps(row) + "\n")
    classes = out / "classes"
    classes.mkdir()
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, [args.pin, args.gson])),
            "-d",
            classes,
            ROOT / "validation/differential/AlkeneRxn.java",
        ],
        check=True,
    )
    summary = dict(
        cases=len(cases),
        sites=sites,
        rdkit=rdBase.rdkitVersion,
        input=digest(src),
        gson=digest(args.gson),
        builds={},
    )
    for k, jar in builds.items():
        cp = os.pathsep.join(map(str, [classes, jar, args.gson]))
        dest = out / f"{k}.jsonl"
        invoke("AlkeneRxn", cp, src, dest)
        failures = audit(cases, dest, out / f"{k}.audit.jsonl")
        summary["builds"][k] = dict(
            jar=digest(jar), capture=digest(dest), failures=failures
        )
        print(k, failures, flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if not summary["builds"]["pin"]["failures"]:
        capture_controls(cases[0], out / "pin.jsonl")
    if any(b["failures"] for b in summary["builds"].values()):
        raise SystemExit("differences retained in audit files")


if __name__ == "__main__":
    main()
