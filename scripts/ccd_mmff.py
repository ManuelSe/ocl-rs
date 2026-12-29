"""Development-only differential MMFF94 typing and charge audit."""

import argparse
import hashlib
import json
import math
import subprocess
from collections import Counter
from pathlib import Path

from ccd_sketch import ROOT, digest, require
from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as ff

VALENCE = {1: 1, 6: 4, 7: 3, 8: 2, 9: 1, 17: 1, 35: 1}
SOURCE = ROOT / "validation/differential/CcdMMFF.java"


def eligible(row, rings=False, unsaturated=False, ions=False, pairs=False):
    atoms, bonds = row["atoms"], row["bonds"]
    n = len(atoms)
    if pairs:
        sites = sorted((a[0], a[2]) for a in atoms if a[2] != 0)
        if sites != [(7, 1), (8, -1)]:
            return False
    elif ions:
        sites = [(a[0], a[2]) for a in atoms if a[2] != 0]
        if sites not in ([(7, 1)], [(8, -1)]):
            return False
    elif unsaturated:
        if len(bonds) < n or not any(order > 1 for _, _, order in bonds):
            return False
    elif rings:
        if len(bonds) < n or any(order != 1 for _, _, order in bonds):
            return False
    elif len(bonds) != n - 1:
        return False
    if any(
        a[0] not in VALENCE or a[1] != 0 or (not (ions or pairs) and a[2] != 0)
        for a in atoms
    ):
        return False
    if not {1, 6} <= {a[0] for a in atoms}:
        return False
    used = [0] * n
    edges = [[] for _ in atoms]
    for i, j, o in bonds:
        if o not in (1, 2, 3):
            return False
        used[i] += o
        used[j] += o
        edges[i].append(j)
        edges[j].append(i)
    if used != [VALENCE[a[0]] + a[2] for a in atoms]:
        return False
    seen = {0}
    stack = [0]
    while stack:
        for a in edges[stack.pop()]:
            if a not in seen:
                seen.add(a)
                stack.append(a)
    return len(seen) == n


def compare(row, keep_bonds=False):
    m = Chem.RWMol()
    for atom in row["atoms"]:
        a = Chem.Atom(atom[0])
        a.SetFormalCharge(atom[2])
        a.SetNoImplicit(True)
        m.AddAtom(a)
    for a, b, order in row["bonds"]:
        m.AddBond(
            a,
            b,
            (None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)[
                order
            ],
        )
    if keep_bonds:
        flags = Chem.SanitizeFlags
        ops = int(flags.SANITIZE_ALL) & ~int(
            flags.SANITIZE_SETAROMATICITY | flags.SANITIZE_KEKULIZE
        )
        Chem.SanitizeMol(m, sanitizeOps=ops)
        for i, j, order in row["bonds"]:
            require(
                m.GetBondBetweenAtoms(i, j).GetBondTypeAsDouble() == order,
                "bond changed",
            )
        for i, atom in enumerate(row["atoms"]):
            require(m.GetAtomWithIdx(i).GetFormalCharge() == atom[2], "charge changed")
    else:
        Chem.SanitizeMol(m)
    p = ff.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
    if p is None:
        return None
    return [
        (p.GetMMFFAtomType(i), p.GetMMFFFormalCharge(i), p.GetMMFFPartialCharge(i))
        for i in range(m.GetNumAtoms())
    ]


def evaluate(a, b, net=0):
    require(len(a) == len(b), "atom count")
    mismatches = set()
    for x, y in zip(a, b, strict=True):
        for values in [x, y]:
            require(
                len(values) == 3 and all(map(math.isfinite, values)), "invalid result"
            )
        if x[0] != y[0]:
            mismatches.add("type")
        if x[1] != y[1]:
            mismatches.add("formal")
        if abs(x[2] - y[2]) > 1.0e-12:
            mismatches.add("partial")
    for name, c in [("formalSum", 1), ("partialSum", 2)]:
        if any(abs(math.fsum(x[c] for x in data) - net) > 1.0e-10 for data in (a, b)):
            mismatches.add(name)
    return sorted(mismatches)


def read(lines, key, mode, n):
    fields = next(lines).split()
    require(
        len(fields) >= 3 and fields[:2] == [key, str(mode)], "record or mode mismatch"
    )
    if fields[2].startswith("error="):
        return fields[2]
    require(len(fields) == n + 2, "truncated capture")
    return [tuple(map(float, v.split(","))) for v in fields[2:]]


def audit(records, path, keep_bonds=False):
    counts = Counter()
    bad = {}
    with path.open() as stream:
        for key, row in records.items():
            n = len(row["atoms"])
            net = sum(a[2] for a in row["atoms"])
            obs = [read(stream, key, i, n) for i in range(4)]
            rd = compare(row, keep_bonds)
            counts.update(records=1, atoms=n)
            flags = set()
            if rd is None:
                flags.add("comparisonMissing")
            else:
                flags.update("comparison-" + f for f in evaluate(rd, rd, net))
            for v in obs:
                if isinstance(v, str) != isinstance(obs[0], str) or (
                    isinstance(v, str) and v != obs[0]
                ):
                    flags.add("order-typing")
                if isinstance(v, str):
                    flags.add(v)
                    continue
                flags.update("java-" + f for f in evaluate(v, v, net))
                if rd is not None:
                    flags.update(
                        f for f in evaluate(v, rd, net) if not f.endswith("Sum")
                    )
                if isinstance(obs[0], list):
                    flags.update(
                        "order-" + f
                        for f in evaluate(v, obs[0], net)
                        if not f.endswith("Sum")
                    )
            if flags:
                bad[key] = sorted(flags)
                counts.update(flags)
        require(not stream.read(), "extra capture")
    return {"counts": counts, "differences": bad}


def controls():
    # Offsetting errors must be detectable even if their sum is unchanged.
    q = [(1, 0, -0.15), (6, 0, 0.15)]
    require(not evaluate(q, q), "unchanged pair")
    require(
        set(evaluate(q, q, -1)) == {"formalSum", "partialSum"}, "missing net charge"
    )
    ion = [(1, 0, 0.2), (34, 1, 0.8)]
    require(not evaluate(ion, ion, 1), "positive vector")
    for flag, trial in [
        ("type", [(2, 0, -0.15), q[1]]),
        ("formal", [(1, 1, -0.15), (6, -1, 0.15)]),
        ("partial", [(1, 0, -0.14), (6, 0, 0.14)]),
        ("formalSum", [(1, 1, -0.15), q[1]]),
        ("partialSum", [(1, 0, -0.16), q[1]]),
    ]:
        require(flag in evaluate(trial, q), flag)
    for line in ["Y 0 1,0,0", "X 1 1,0,0", "X 0", "X 0 1,0,nan", "X 0 1,0"]:
        try:
            v = read(iter([line]), "X", 0, 1)
            evaluate(v, v)
        except ValueError:
            continue
        raise AssertionError(line)
    # Nitromethane has net zero with two explicitly charged sites.
    nitro = {
        "atoms": [[6, 0, 0], [7, 0, 1], [8, 0, -1], [8, 0, 0]] + [[1, 0, 0]] * 3,
        "bonds": [[0, 1, 1], [1, 2, 1], [1, 3, 2]] + [[0, i, 1] for i in range(4, 7)],
    }
    require(eligible(nitro, pairs=True), "charge pair")
    require(not eligible(nitro) and not eligible(nitro, ions=True), "pair overlap")
    nitro["atoms"][2][2] = 0
    require(not eligible(nitro, pairs=True), "missing anion")
    nitro["atoms"][2][2] = -1
    nitro["bonds"][1][2] = 2
    require(not eligible(nitro, pairs=True), "invalid pair valence")
    # A triangle plus a disconnected component also has n-1 edges.
    elements = [6, 6, 6, 6] + [1] * 10
    row = {
        "atoms": [[x, 0, 0] for x in elements],
        "bonds": [[0, 1, 1], [1, 2, 1], [2, 0, 1]]
        + [[a, i + 4, 1] for i, a in enumerate([0, 0, 1, 1, 2, 2, 3, 3, 3, 3])],
    }
    require(not eligible(row), "disconnected graph")
    ring = {
        "atoms": [[z, 0, 0] for z in [6] * 3 + [1] * 6],
        "bonds": row["bonds"][:3] + [[i // 2, i + 3, 1] for i in range(6)],
    }
    require(eligible(ring, True) and not eligible(ring), "cyclopropane")
    ring["atoms"][0][2] = None
    require(not eligible(ring, True), "missing charge")
    ring["atoms"][0][2] = 0
    ring["bonds"][0][2] = 2
    ring["bonds"][3:] = [[0, 3, 1], [1, 4, 1], [2, 5, 1], [2, 6, 1]]
    ring["atoms"] = ring["atoms"][:-2]
    require(
        not eligible(ring, True) and eligible(ring, unsaturated=True),
        "unsaturated cycle",
    )


def fused():
    """Two alternating perimeters for every neutral C/N substitution of azulene."""
    sites = (0, 1, 2, 4, 5, 6, 7, 8)
    for phase in range(2):
        for mask in range(256):
            nitrogen = {v for i, v in enumerate(sites) if mask & (1 << i)}
            atoms = [[7 if i in nitrogen else 6, 0, 0] for i in range(10)]
            bonds = [[i, (i + 1) % 10, 1 + (i + phase) % 2] for i in range(10)]
            bonds.append([3, 9, 1])
            for i in sites:
                if i not in nitrogen:
                    bonds.append([i, len(atoms), 1])
                    atoms.append([1, 0, 0])
            row = {"atoms": atoms, "bonds": bonds}
            used = [0] * len(atoms)
            for i, j, order in bonds:
                used[i] += order
                used[j] += order
            require(used == [VALENCE[a[0]] for a in atoms], "invalid fused graph")
            yield f"{mask}-{phase}", row


def main():
    controls()
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group()
    group.add_argument(
        "--fused",
        action="store_true",
        help="generate the 512 synthetic fused graphs instead of selecting CCD rows",
    )
    group.add_argument(
        "--pairs",
        action="store_true",
        help="include all graphs with one positive nitrogen and one negative oxygen",
    )
    group.add_argument(
        "--ions",
        action="store_true",
        help="sample singly charged oxygen and nitrogen records",
    )
    group.add_argument(
        "--unsaturated",
        action="store_true",
        help="sample 512 cyclic graphs with multiple bonds",
    )
    group.add_argument(
        "--rings",
        action="store_true",
        help="select saturated cyclic records instead of trees",
    )
    p.add_argument(
        "--keep-bonds",
        action="store_true",
        help="retain localized bond orders on input to the RDKit MMFF model",
    )
    p.add_argument("reference", type=Path, nargs="?")
    p.add_argument("jar", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_intermixed_args()
    require(rdBase.rdkitVersion == "2025.09.3", "comparison version")
    require((args.reference is None) == args.fused, "supply a reference only for CCD")
    if args.fused:
        expected = "synthetic-azulene-1"
        records = dict(fused())
        require(len(records) == 512, "missing fused graph")
    else:
        expected = json.loads((ROOT / "reports/ccd.json").read_text())["inputs"][
            "reference.jsonl"
        ]
        require(digest(args.reference) == expected, "wrong development rows")
        with args.reference.open() as f:
            records = {
                r["id"]: r
                for r in map(json.loads, f)
                if eligible(r, args.rings, args.unsaturated, args.ions, args.pairs)
            }
    require(records, "empty development selection")
    if args.ions:
        order = sorted(
            records,
            key=lambda k: (
                hashlib.sha256(("ccd-ions-1/" + k).encode("ascii")).digest(),
                k,
            ),
        )
        signs = {k: sum(a[2] for a in r["atoms"]) for k, r in records.items()}
        require(set(signs.values()) == {-1, 1}, "missing charge stratum")
        selected = []
        for sign in (-1, 1):
            selected.extend([k for k in order if signs[k] == sign][:512])
        records = {k: records[k] for k in selected}
    if args.unsaturated:

        def rank(key):
            return hashlib.sha256(("ccd-mmff-1/" + key).encode("ascii")).digest(), key

        require(len(records) >= 512, "too few cyclic inputs")
        records = {k: records[k] for k in sorted(records, key=rank)[:512]}
    target = args.out
    target.mkdir(exist_ok=False, parents=True)
    with (target / "input").open("w") as f:
        for key, row in records.items():
            print(
                key,
                len(row["atoms"]),
                *(str(a[0]) + (":" + str(a[2]) if a[2] else "") for a in row["atoms"]),
                *(v for b in row["bonds"] for v in b),
                file=f,
            )
    subprocess.run(
        ["javac", "-proc:none", "-cp", args.jar, "-d", target, SOURCE], check=True
    )
    for i in [1, 2]:
        with (target / "input").open("rb") as src, (target / f"pass{i}").open(
            "wb"
        ) as dst:
            subprocess.run(
                ["java", "-ea", "-Xmx512m", "-cp", f"{target}:{args.jar}", "CcdMMFF"],
                stdin=src,
                stdout=dst,
                check=True,
            )
    first = target / "pass1"
    require(digest(first) == digest(target / "pass2"), "unstable capture")
    data = audit(records, first, args.keep_bonds)
    if args.keep_bonds:
        data["comparisonInput"] = "localized"
    data.update(
        source=expected,
        selected=digest(target / "input"),
        capture=digest(first),
        jar=digest(args.jar),
        rdkit=rdBase.rdkitVersion,
    )
    (target / "report.json").write_text(
        json.dumps(data, sort_keys=True, indent=2) + "\n"
    )
    print(data["counts"])
    require(not data["differences"], "inspect differences in report.json")


if __name__ == "__main__":
    main()
