"""Independent MMFF94 differential on neutral, synthetic fused Kekulé graphs."""

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

from rdkit import Chem, rdBase
from rdkit.Chem import rdForceFieldHelpers as ff

ROOT = Path(__file__).resolve().parents[1]


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def matchings(edges, free):
    if not free:
        yield frozenset()
        return
    i = min(free)
    for j in sorted(free - {i}):
        if (i, j) in edges:
            for tail in matchings(edges, free - {i, j}):
                yield tail | {(i, j)}


def fuse(n, edges, i):
    path = [i, n, n + 1, n + 2, n + 3, i + 1]
    return n + 4, edges | {tuple(sorted(pair)) for pair in zip(path, path[1:])}


def skeletons():
    for size in (5, 7, 9):
        n = size + 3
        edges = {(i, i + 1) for i in range(n - 1)} | {(0, n - 1), (3, n - 1)}
        yield str(size), n, edges
        # Both ends must be free of a previous junction.
        sites = [i for i in range(n - 1) if i not in (2, 3, n - 2)]
        for i in sites:
            label = f"{size}-{i}"
            m, first = fuse(n, edges, i)
            yield label, m, first
            for j in sites:
                if j > i + 1:
                    yield f"{label}-{j}", *fuse(m, first, j)
            for j in range(n, n + 3):
                yield f"{label}x{j}", *fuse(m, first, j)


def generate():
    for label, n, edges in skeletons():
        degree = Counter(a for pair in edges for a in pair)
        check(set(degree) == set(range(n)) and set(degree.values()) <= {2, 3}, label)
        sites = [i for i in range(3) if degree[i] == 2]
        for phase, doubles in enumerate(matchings(edges, set(range(n)))):
            for site in [None, *sites]:
                key = f"{label}/{phase}/{site}"
                atoms = [7 if i == site else 6 for i in range(n)]
                bonds = [
                    (i, j, 2 if (i, j) in doubles else 1) for i, j in sorted(edges)
                ]
                for i in range(n):
                    if degree[i] == 2 and i != site:
                        bonds.append((i, len(atoms), 1))
                        atoms.append(1)
                yield key, n, atoms, bonds


def reference(atoms, bonds, fixed):
    m = Chem.RWMol()
    for z in atoms:
        atom = Chem.Atom(z)
        atom.SetNoImplicit(True)
        m.AddAtom(atom)
    for i, j, order in bonds:
        m.AddBond(i, j, Chem.BondType.DOUBLE if order == 2 else Chem.BondType.SINGLE)
    flags = Chem.SanitizeFlags
    ops = flags.SANITIZE_ALL
    if fixed:
        ops ^= flags.SANITIZE_KEKULIZE | flags.SANITIZE_SETAROMATICITY
    Chem.SanitizeMol(m, sanitizeOps=ops)
    if fixed:
        for i, j, order in bonds:
            check(
                m.GetBondBetweenAtoms(i, j).GetBondTypeAsDouble() == order,
                "RDKit changed bond order",
            )
    p = ff.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
    if p is None:
        return None
    return {
        "types": [p.GetMMFFAtomType(i) for i in range(len(atoms))],
        "formal": [p.GetMMFFFormalCharge(i) for i in range(len(atoms))],
        "partial": [p.GetMMFFPartialCharge(i) for i in range(len(atoms))],
    }


def capture(stream, key, mode, count):
    fields = next(stream).split()
    check(fields[:2] == [key, str(mode)], (key, mode, fields[:2]))
    if fields[2].startswith("error="):
        return {"error": fields[2]}
    check(len(fields) == count + 2, key)
    triples = [part.split(",") for part in fields[2:]]
    sums = [math.fsum(float(row[j]) for row in triples) for j in (1, 2)]
    check(all(map(math.isfinite, sums)), key)
    return {
        "types": [int(row[0]) for row in triples],
        "formal": [float(row[1]) for row in triples],
        "partial": [float(row[2]) for row in triples],
        "net": sums,
    }


def audit(row, stats):
    for version, values in row["java"].items():
        counts = stats[version]
        first = values[0]
        counts["cases"] += 1
        counts["heavy_atoms"] += row["n"]
        counts["atoms"] += row["total"]
        counts["java_errors"] += sum("error" in item for item in values)
        if any("error" in item for item in values):
            continue
        counts["order_type_changes"] += any(
            r["types"] != first["types"] for r in values
        )
        counts["order_charge_changes"] += any(
            abs(x - y) > 1e-12
            for r in values
            for field in ("formal", "partial")
            for x, y in zip(first[field], r[field], strict=True)
        )
        counts["bad_net"] += any(abs(q) > 1e-10 for r in values for q in r["net"])
        parent = row["java"]["parent"][0].get("types")
        if parent:
            counts["changed"] += parent != first["types"]
        for kind in ("fixed", "standard"):
            ref = row[kind]
            if ref is None:
                counts["missing_" + kind] += 1
                continue
            errors = sum(
                x != y for x, y in zip(first["types"], ref["types"], strict=True)
            )
            counts[kind + "_atom_mismatches"] += errors
            counts[kind + "_graph_mismatches"] += errors != 0
            if kind == "fixed":
                for field in ("formal", "partial"):
                    deltas = [
                        max(abs(obs[field][i] - q) for obs in values)
                        for i, q in enumerate(ref[field])
                    ]
                    counts["max_" + field] = max(counts["max_" + field], max(deltas))
                    counts[field + "_atoms"] += sum(diff > 1e-12 for diff in deltas)
                    counts[field + "_graphs"] += max(deltas) > 1e-12
            if parent:
                counts["lost_" + kind + "_matches"] += sum(
                    old == known != new
                    for old, known, new in zip(
                        parent, ref["types"], first["types"], strict=True
                    )
                )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("jar", type=Path)
    cli.add_argument("trial", type=Path)
    cli.add_argument("narrow", type=Path)
    cli.add_argument("joint", type=Path)
    cli.add_argument("destination", type=Path)
    cli.add_argument(
        "--driver", type=Path, default=ROOT / "validation/differential/CcdMMFF.java"
    )
    args = cli.parse_args()
    check(rdBase.rdkitVersion == "2025.09.3", rdBase.rdkitVersion)
    data = list(generate())
    check(len(data) == len({row[0] for row in data}) == 1500, "graph selection")
    out = args.destination
    out.mkdir(parents=True, exist_ok=False)
    panel = out / "graphs.txt"
    with panel.open("w", encoding="ascii") as f:
        for key, n, atoms, bonds in data:
            print(
                key,
                len(atoms),
                *atoms,
                *(item for bond in bonds for item in bond),
                file=f,
            )
    digest = hashlib.sha256(panel.read_bytes()).hexdigest()
    print("panel SHA-256", digest)
    check(
        digest == "3f159c0fd6b6f902afb0c73fdaee6df1ca0bc244cc210da9850ea72c6dc305ee",
        "input panel drift",
    )
    subprocess.run(
        ["javac", "-proc:none", "-cp", args.jar, "-d", out, args.driver], check=True
    )
    cp = {
        "parent": None,
        "trial": args.trial,
        "narrow": args.narrow,
        "joint": args.joint,
    }
    streams = {}
    for version, overlay in cp.items():
        paths = [out, args.jar]
        if overlay:
            check(
                (
                    overlay
                    / "com/actelion/research/chem/forcefield/mmff/type/Atom.class"
                ).is_file(),
                "missing overlay",
            )
            paths.insert(1, overlay)
        log = out / f"{version}.txt"
        with panel.open("rb") as src, log.open("wb") as dst:
            subprocess.run(
                [
                    "java",
                    "-ea",
                    "-Xmx384m",
                    "-XX:ActiveProcessorCount=2",
                    "-cp",
                    os.pathsep.join(map(str, paths)),
                    "CcdMMFF",
                ],
                stdin=src,
                stdout=dst,
                check=True,
            )
        streams[version] = iter(log.read_text().splitlines())
    stats = {version: Counter() for version in cp}
    different = 0
    with (out / "paired.jsonl").open("w") as dest:
        for key, n, atoms, bonds in data:
            row = {
                "key": key,
                "n": n,
                "total": len(atoms),
                "fixed": reference(atoms, bonds, True),
                "standard": reference(atoms, bonds, False),
                "java": {
                    version: [capture(stream, key, i, len(atoms)) for i in range(4)]
                    for version, stream in streams.items()
                },
            }
            audit(row, stats)
            different += row["java"]["trial"][0].get("types") != row["java"]["narrow"][
                0
            ].get("types")
            print(json.dumps(row, separators=(",", ":"), allow_nan=False), file=dest)
    check(
        all(next(stream, None) is None for stream in streams.values()),
        "extra Java output",
    )
    summary = json.dumps(
        {"trial_narrow_different": different, "versions": stats},
        indent=2,
        sort_keys=True,
    )
    print(summary)
    (out / "summary.json").write_text(summary + "\n")
    if any(
        v
        for counters in stats.values()
        for k, v in counters.items()
        if k
        in {
            "order_type_changes",
            "order_charge_changes",
            "java_errors",
            "missing_fixed",
            "missing_standard",
        }
    ):
        raise SystemExit("Execution or ordering failures recorded in paired.jsonl")
    # Residuals remain visible even when charge conservation is restored.
    if any(
        v
        for k, v in stats["joint"].items()
        if k
        not in {"cases", "atoms", "heavy_atoms", "changed", "max_partial", "max_formal"}
    ):
        raise SystemExit("Joint comparison discrepancies retained in paired.jsonl")


if __name__ == "__main__":
    main()
