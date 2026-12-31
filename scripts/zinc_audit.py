"""Recompute 3HS4 distances directly from mmCIF and RDKit graph matches."""

import json
import math
import sys
from pathlib import Path
import gemmi
import numpy as np
import rdkit
from rdkit import Chem

from zinc_capture import conditions, label, digest, require


def native(folder):
    block = gemmi.cif.read_file(str(folder / "3HS4.cif")).sole_block()
    coords = {}
    for row in block.find(
        "_atom_site.",
        [
            "auth_asym_id",
            "auth_seq_id",
            "auth_comp_id",
            "auth_atom_id",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
        ],
    ):
        chain, res, name, atom, *xyz = row
        if name not in ("AZM", "ZN"):
            continue
        require(chain == "A" and (res, atom) not in coords, "mmCIF site")
        coords[res, atom] = list(map(float, xyz))
    require(len(coords) == 40, "coordinate count")
    ccd = gemmi.cif.read_file(str(folder / "AZM.cif")).sole_block()
    indices = {}
    template = Chem.RWMol()
    for a, z in ccd.find("_chem_comp_atom.", ["atom_id", "type_symbol"]):
        if z != "H":
            indices[a] = template.AddAtom(Chem.Atom(z))
    require(len(indices) == 13, "atoms")
    for i, j, w in ccd.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]):
        if i in indices and j in indices:
            template.AddBond(
                indices[i],
                indices[j],
                {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE}[w],
            )
    target = np.array([[coords[r, k] for k in indices] for r in ("701", "702", "703")])
    return template, indices["N1"], target, np.array(coords["301", "ZN"])


def measure(graph, charge, frame, data):
    query, n, target, zn = data
    query = Chem.RWMol(query)
    query.GetAtomWithIdx(n).SetFormalCharge(charge)
    observed = Chem.RWMol()
    atoms, edges = graph
    idx = {}
    xyz = []
    for i, (z, q, h, *p) in enumerate(atoms):
        if z == 1:
            continue
        atom = Chem.Atom(z)
        atom.SetFormalCharge(q)
        idx[i] = observed.AddAtom(atom)
        xyz.append(p)
    for i, j, w in edges:
        if i in idx and j in idx:
            observed.AddBond(idx[i], idx[j], {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE}[w])
    require(observed.GetNumAtoms() == observed.GetNumBonds() == 13, "graph")
    mappings = observed.GetSubstructMatches(query, uniquify=False)
    require(len(mappings) == 2 and mappings[0][n] == mappings[1][n], "assignments")
    axes = np.array([1, -1, -1] if frame == "pdb" else [1, 1, 1])
    delta = np.array(xyz)[np.array(mappings)][:, None, :, :] - target * axes
    rm = np.sqrt(np.sum(delta * delta, axis=(2, 3)) / 13).min(axis=0)
    dist = np.linalg.norm(xyz[mappings[0][n]] - zn * axes)
    return rm[0], min(rm[1:]), dist, abs(dist - np.linalg.norm(target[0, n] - zn))


def audit(archive, folder, report):
    ref = json.loads(report.read_text())
    require(digest(folder / "captures.json") == ref["manifest"], "manifest")
    manifest = json.loads((folder / "captures.json").read_text())
    data = native(archive)
    count = 0
    largest = 0
    for args in conditions():
        src = folder / (label(args) + ".jsonl")
        require(digest(src) == manifest["records"][label(args)], "capture")
        records = list(map(json.loads, src.read_text().splitlines()))
        scores = ref["cases"][label(args[:-2])]
        require(records[-1] == ["done", 4] and len(records) == 8, "incomplete")
        for row, values in zip(records[3:-1], scores["poses"], strict=True):
            x = measure(row[3], args[3], args[2], data)
            for got, key in zip(x, ("rmsd", "wrong", "distance", "error"), strict=True):
                d = float(abs(got - values[key]))
                require(math.isfinite(d) and d <= 1e-12, "distance")
                largest = max(largest, d)
            count += 1
    require(count == 1536, "poses")
    return dict(
        poses=count,
        maxError=largest,
        rdkit=rdkit.__version__,
        gemmi=gemmi.__version__,
        numpy=np.__version__,
        report=digest(report),
        code=digest(Path(__file__)),
    )


if __name__ == "__main__":
    print(json.dumps(audit(*map(Path, sys.argv[1:])), indent=2, sort_keys=True))
