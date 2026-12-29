"""Local 2D CCD reaction writer/reader interoperability. No network or holdout inputs."""

import argparse
from collections import Counter
from copy import deepcopy
from itertools import product
import json
import os
from pathlib import Path
import subprocess

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions as reactions, rdDepictor

from ccd_rxn import (
    ORDER,
    PAIRS,
    PATHS,
    PRIORITY,
    ROOT,
    digest,
    expected,
    label,
    load,
    require,
)


def inputs(folder):
    # load() checks both development files against the recorded SHA-256 before selection.
    data = load(folder)
    molecules = {}
    with (folder / "requests.jsonl").open() as stream:
        for row in map(json.loads, stream):
            name = row["id"]
            if name not in ORDER:
                continue
            mol = Chem.MolFromMolBlock(row["mol"], removeHs=False)
            require(mol is not None and mol.GetConformer().Is3D(), name)
            for a in mol.GetAtoms():
                a.SetIntProp("original", a.GetIdx())
            mol = Chem.RemoveHs(mol)
            require(mol.GetNumAtoms() == len(ORDER[name]), name + " hydrogens")
            molecules[name] = mol
    require(molecules.keys() == ORDER.keys(), "development components")
    return data, molecules


def mapped(n, complement):
    return 1000 - n if complement else n


def component(name, molecules, reverse, complement, invert):
    mol = Chem.Mol(molecules[name])
    if reverse:
        mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
        # RenumberAtoms drops molecule properties. Restore the input chiral flag.
        mol.SetIntProp(
            "_MolFileChiralFlag", molecules[name].GetIntProp("_MolFileChiralFlag")
        )
    for a in mol.GetAtoms():
        n = label(name, a.GetIntProp("original"))
        if n in invert:
            require(a.InvertChirality(), "unassigned inversion")
        a.SetAtomMapNum(mapped(n, complement))
    rdDepictor.Compute2DCoords(mol, forceRDKit=True)
    return mol


def records(data, molecules):
    for pair, start, v3, swap, complement in product(
        PAIRS, range(2), range(2), range(2), range(2)
    ):
        name = pair[start]
        options = [(), (999,)]
        if name in ("ILE", "DIL"):
            options.extend([(67,), (999, 67)])
        for invert in options:
            rxn = reactions.ChemicalReaction()
            oracle = []
            for side, add in enumerate(
                (rxn.AddReactantTemplate, rxn.AddProductTemplate)
            ):
                reverse = bool(side ^ swap)
                flip = invert if side else ()
                parts = [name, "GLY"]
                if reverse:
                    parts.reverse()
                graph = {}
                for key in parts:
                    add(component(key, molecules, reverse, complement, flip))
                    for raw, (z, h, edges, cip) in expected(data[key], 0).items():
                        n = int(raw)
                        require(n not in graph, "map collision")
                        graph[n] = [z, h, edges, 3 - cip if n in flip else cip]
                oracle.append(graph)
            text = reactions.ReactionToRxnBlock(rxn, False, bool(v3))
            case = f"{name}-{2+v3}-{swap}-{complement}-" + (
                ".".join(map(str, invert)) or "retain"
            )
            yield dict(id=case, rxn=text), oracle, bool(complement)


def rdkit_side(parts, complement):
    out = []
    for mol in parts:
        require(not mol.GetConformer().Is3D(), "external layout")
        require(
            all(a.GetAtomicNum() != 1 for a in mol.GetAtoms()),
            "explicit hydrogen vertex",
        )
        stereo = set()
        for g in mol.GetStereoGroups():
            require(
                g.GetGroupType() == Chem.StereoGroupType.STEREO_ABSOLUTE,
                "relative stereo",
            )
            stereo.update(a.GetAtomMapNum() for a in g.GetAtoms())
        chiral = (
            mol.HasProp("_MolFileChiralFlag")
            and mol.GetIntProp("_MolFileChiralFlag") == 1
        )
        part = []
        for atom in mol.GetAtoms():
            raw = atom.GetAtomMapNum()
            neighbors = [a.GetAtomMapNum() for a in atom.GetNeighbors()]
            edges = [
                [b.GetOtherAtom(atom).GetAtomMapNum(), b.GetBondTypeAsDouble()]
                for b in atom.GetBonds()
            ]
            tag = atom.GetChiralTag()
            hand = 0
            if tag != Chem.ChiralType.CHI_UNSPECIFIED:
                require(chiral or raw in stereo, "absolute configuration")
                order = [
                    mapped(k, complement) for k in PRIORITY[mapped(raw, complement)]
                ]
                require(sorted(order) == sorted(neighbors), "ligands")
                # In RDKit neighbor order the single non-vertex hydrogen is last.
                indices = [order.index(n) for n in neighbors]
                swaps = sum(
                    x > y for i, x in enumerate(indices) for y in indices[i + 1 :]
                )
                hand = {
                    Chem.ChiralType.CHI_TETRAHEDRAL_CW: 1,
                    Chem.ChiralType.CHI_TETRAHEDRAL_CCW: 2,
                }[tag]
                if swaps % 2:
                    hand = 3 - hand
            part.append(
                dict(
                    map=raw,
                    element=atom.GetAtomicNum(),
                    mass=atom.GetIsotope(),
                    charge=atom.GetFormalCharge(),
                    # RDKit may record the single H as an atom property. No H vertices are allowed.
                    implicit=atom.GetTotalNumHs(),
                    explicit=0,
                    edges=edges,
                    cip=hand,
                    group=0,
                )
            )
        out.append(part)
    return out


def external(text, complement):
    rxn = reactions.ReactionFromRxnBlock(
        text, sanitize=True, removeHs=False, strictParsing=True
    )
    require(rxn is not None and rxn.GetNumAgentTemplates() == 0, "external parse")
    return [
        rdkit_side(parts, complement)
        for parts in (rxn.GetReactants(), rxn.GetProducts())
    ]


def check(oracle, complement, value):
    require(isinstance(value, list) and len(value) == 2, "reaction sides")
    for side, graph in zip(value, oracle, strict=True):
        require(len(side) == 2, "participant count")
        seen = set()
        for part in side:
            tags = {mapped(a["map"], complement) for a in part}
            role = {k for k in graph if (k >= 100 and k < 200) == (101 in tags)}
            require(
                tags == role and len(tags) == len(part) and not seen.intersection(tags),
                "maps",
            )
            seen.update(tags)
            for atom in part:
                if "xyz" in atom:
                    require(atom["xyz"][2] == 0, "Java layout")
                n = mapped(atom["map"], complement)
                z, h, edges, hand = graph[n]
                require(
                    atom["element"] == z and atom["mass"] == atom["charge"] == 0,
                    "identity",
                )
                require(atom["implicit"] == h and atom["explicit"] == 0, "hydrogens")
                require(
                    sorted([mapped(k, complement), order] for k, order in atom["edges"])
                    == edges,
                    "edges",
                )
                require(atom["cip"] == hand and atom["group"] == 0, "hand")
        require(seen == set(graph), "participants")


def controls(oracle, complement, value):
    check(oracle, complement, value)
    for field, bad in (
        ("map", 0),
        ("implicit", 0),
        ("cip", 0),
        ("cip", 3),
        ("edges", []),
        ("charge", 1),
        ("group", 1),
    ):
        changed = deepcopy(value)
        center = next(
            a for p in changed[1] for a in p if mapped(a["map"], complement) == 999
        )
        center[field] = 3 - center[field] if field == "cip" and bad == 3 else bad
        try:
            check(oracle, complement, changed)
        except ValueError:
            continue
        raise AssertionError("mutation escaped " + field)


def invoke(cls, cp, src, dest):
    with src.open("rb") as inp, dest.open("wb") as out, dest.with_suffix(".log").open(
        "wb"
    ) as log:
        subprocess.run(
            ["java", "-ea", "-Xmx256m", "-XX:ActiveProcessorCount=2", "-cp", cp, cls],
            check=True,
            stdin=inp,
            stdout=out,
            stderr=log,
            timeout=120,
        )


def audit(cases, raw, files, dest):
    counts = Counter()
    with raw.open() as a, files.open() as b, dest.open("w") as stream:
        for (row, oracle, comp), obs, emitted in zip(
            cases, map(json.loads, a), map(json.loads, b), strict=True
        ):
            require(row["id"] == obs["id"] == emitted["id"], "case order")
            errors = {}
            for path in PATHS + ["input", "rxn2", "rxn3"]:
                try:
                    if path in PATHS:
                        value = obs[path]
                    else:
                        value = external(
                            row["rxn"] if path == "input" else emitted[path], comp
                        )
                    check(oracle, comp, value)
                    # Apply the wrong, all-retention hypothesis to every changed product.
                    if not row["id"].endswith("-retain"):
                        try:
                            check([oracle[0], oracle[0]], comp, value)
                        except ValueError as e:
                            require(str(e) == "hand", "non-stereo mismatch")
                        else:
                            raise AssertionError(
                                "inverted product accepted as retention"
                            )
                except Exception as e:
                    errors[path] = f"{type(e).__name__}: {e}"
                    counts[path] += 1
            stream.write(json.dumps(dict(id=row["id"], errors=errors)) + "\n")
    return dict(counts)


def main():
    ap = argparse.ArgumentParser()
    for name in ("development", "output", "gson", "pin"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--candidate", action="append", default=[])
    args = ap.parse_args()
    require(
        digest(args.pin) == json.loads((ROOT / "reports/ccd.json").read_text())["jar"],
        "pin",
    )
    builds = {"pin": args.pin}
    for spec in args.candidate:
        k, path = spec.split("=", 1)
        require(k.isalnum() and k not in {*builds, "input", "summary"}, "candidate")
        builds[k] = Path(path)
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    data, molecules = inputs(args.development)
    for left, right in PAIRS:
        require(expected(data[left], 0) == expected(data[right], 2), "CCD mirror pair")
    cases = list(records(data, molecules))
    require(len(cases) == len({x[0]["id"] for x in cases}) == 224, "case count")
    require(
        sum(not r["id"].endswith("-retain") for r, _, _ in cases) == 128, "inversions"
    )
    row, oracle, comp = cases[0]
    controls(oracle, comp, external(row["rxn"], comp))
    src = out / "input.jsonl"
    with src.open("w") as f:
        for r, _, _ in cases:
            f.write(json.dumps(r) + "\n")
    classes = out / "classes"
    classes.mkdir()
    names = ["CcdRxn", "RdkitRxn"]
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, [args.pin, args.gson])),
            "-d",
            classes,
            *(ROOT / "validation/differential" / (n + ".java") for n in names),
        ],
        check=True,
    )
    summary = dict(
        rdkit=rdBase.rdkitVersion, input=digest(src), gson=digest(args.gson), builds={}
    )
    for k, jar in builds.items():
        cp = os.pathsep.join(map(str, [classes, jar, args.gson]))
        paths = [out / f"{k}.{n}.jsonl" for n in names]
        for cls, dest in zip(names, paths, strict=True):
            invoke(cls, cp, src, dest)
        failures = audit(cases, *paths, out / f"{k}.audit.jsonl")
        summary["builds"][k] = dict(
            jar=digest(jar), captures=list(map(digest, paths)), failures=failures
        )
        print(k, failures)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if any(b["failures"] for b in summary["builds"].values()):
        raise SystemExit("differences retained in audit files")


if __name__ == "__main__":
    main()
