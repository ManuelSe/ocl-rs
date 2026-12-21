"""Optional development comparison against the companion wwPDB mmCIF dictionary."""

import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
import gemmi

CIF = "components.cif.gz"
SDF = "components-pub.sdf.gz"
DIGESTS = {
    CIF: "c6f5d899d8d87d7a51256ce35c67329fe14a9c39e69ab4be137e67598c6da729",
    SDF: "b6f3364633fb4d92489fcf1ac09e8e462024ed528a72698793215504972fa9bd",
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def dump(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":"))


def partition(symbols):
    counts = Counter(a.upper() for a in symbols if a.upper() not in ("H", "D", "T"))
    key = ",".join(f"{k}{v}" for k, v in sorted(counts.items()))
    digest = hashlib.sha256(("ocl-rs-ccd-v1/" + key).encode()).hexdigest()
    return digest, "holdout" if int(digest, 16) % 5 == 0 else "development"


def records(path):
    with gzip.open(path, "rt", encoding="latin1") as stream:
        record = []
        for line in stream:
            if line.rstrip() == "$$$$":
                require(record, "empty record")
                yield record[0].strip(), "".join(record)
                record = []
            else:
                record.append(line)
        require(not record, "unterminated record")


def reference(block):
    data = block.get_mmcif_category("_chem_comp_atom.")
    edges = block.get_mmcif_category("_chem_comp_bond.")
    names = data.get("atom_id", [])
    idx = {name: i for i, name in enumerate(names)}
    require(len(idx) == len(names), "duplicate atom identifier " + block.name)
    atoms = []
    for i, symbol in enumerate(data.get("type_symbol", [])):
        xyz = [data[f"pdbx_model_Cartn_{axis}_ideal"][i] for axis in "xyz"]
        elem = symbol.upper()
        number = 1 if elem in ("H", "D", "T") else gemmi.Element(elem).atomic_number
        charge = data["charge"][i]
        atoms.append(
            [
                number,
                {"D": 2, "T": 3}.get(elem, 0),
                int(charge) if charge else None,
                *[float(v) if v else None for v in xyz],
            ]
        )
    bonds = []
    for i, order in enumerate(edges.get("value_order", [])):
        a, b = sorted(idx[edges[key][i]] for key in ("atom_id_1", "atom_id_2"))
        bonds.append([a, b, {"SING": 1, "DOUB": 2, "TRIP": 3}.get(order, order)])
    return dict(id=block.name, atoms=atoms, bonds=sorted(bonds))


def prepare(src, dest):
    require(gemmi.__version__ == "0.7.3", "Gemmi version")
    for name, digest in DIGESTS.items():
        require(sha(src / name) == digest, "unexpected source " + name)
    db = gemmi.cif.read(str(src / CIF))
    blocks = {b.name: b for b in db}
    require(len(blocks) == len(db) == 52426, "dictionary keys")
    dest.mkdir(parents=True, exist_ok=True)
    groups = {}
    counts = Counter()
    with (
        (dest / "requests.jsonl").open("w") as inputs,
        (dest / "reference.jsonl").open("w") as refs,
        (dest / "split.tsv").open("w") as split,
    ):
        for key, mol in records(src / SDF):
            block = blocks.pop(key)
            family, subset = partition(block.find_values("_chem_comp_atom.type_symbol"))
            require(groups.setdefault(family, subset) == subset, "partition overlap")
            counts[subset] += 1
            split.write(f"{key}\t{family}\t{subset}\n")
            if subset == "development":
                refs.write(dump(reference(block)) + "\n")
                inputs.write(dump(dict(id=key, mol=mol)) + "\n")
    require(
        not blocks and counts == {"development": 41857, "holdout": 10569},
        "source membership",
    )
    print(counts, Counter(groups.values()))


def f32(x):
    import struct

    return struct.unpack("f", struct.pack("f", float(x)))[0]


def sdf_fields(request, ref):
    # Independently read the fixed columns used in this V2000 snapshot.
    lines = request["mol"].splitlines()
    require(lines[0] == ref["id"] and lines[3].endswith("V2000"), "source identity")
    n, m = int(lines[3][:3]), int(lines[3][3:6])
    require(n == len(ref["atoms"]) and m == len(ref["bonds"]), "source counts")
    positions, charges = [], []
    for line, atom in zip(lines[4 : 4 + n], ref["atoms"], strict=True):
        symbol = line[31:34].strip().upper()
        z = 1 if symbol in ("D", "T") else gemmi.Element(symbol).atomic_number
        require(z == atom[0], "source element")
        xyz = [float(line[j : j + 10]) for j in (0, 10, 20)]
        if None not in atom[3:]:
            require(xyz == atom[3:], "source coordinates")
        positions.append([f32(xyz[0]), -f32(xyz[1]), -f32(xyz[2])])
        code = int(line[36:39].strip() or 0)
        charges.append(0 if code in (0, 4) else 4 - code)
    bonds = []
    for line in lines[4 + n : 4 + n + m]:
        u, v, order = [int(line[j : j + 3]) for j in (0, 3, 6)]
        bonds.append([min(u, v) - 1, max(u, v) - 1, order])
    require(sorted(bonds) == ref["bonds"], "source bonds")
    for line in lines[4 + n + m :]:
        if line.startswith("M  CHG"):
            count, *fields = map(int, line[6:].split())
            require(2 * count == len(fields), "charge fields")
            for i, value in zip(fields[::2], fields[1::2], strict=True):
                require(1 <= i <= n, "charge index")
                charges[i - 1] = value
    for charge, atom in zip(charges, ref["atoms"], strict=True):
        require(atom[2] is None or atom[2] == charge, "source charge")
    return positions, charges


def compare(ref, actual, positions, charges, layout):
    import math

    require(actual["id"] == ref["id"], "row identity")
    if not actual["ok"]:
        require(
            actual.get("error") == "parser-exception" and ref["id"] == "WUX",
            "unexpected failure",
        )
        return actual
    atoms = []
    for atom, row, charge, xyz in zip(
        ref["atoms"], actual["atoms"], charges, positions, strict=True
    ):
        require(row[:3] == [*atom[:2], charge], "atom properties")
        require(len(row) == 6 and all(math.isfinite(x) for x in row[3:]), "position")
        if layout:
            require(row[5] == 0, "invented layout outside plane")
            atoms.append(row[:3])
        else:
            require(xyz == row[3:], "parsed position")
            atoms.append(row)
    bonds = sorted([min(i, j), max(i, j), k] for i, j, k in actual["bonds"])
    require(bonds == ref["bonds"], "connectivity or order")
    return dict(id=ref["id"], atoms=atoms, bonds=bonds)


def controls():
    ref = dict(id="probe", atoms=[[6, 0, 0], [1, 2, 0]], bonds=[[0, 1, 1]])
    xyz = [[1, 2, 3], [4, 5, 6]]
    actual = dict(
        id="probe",
        ok=True,
        atoms=[[6, 0, 0, 1, 2, 3], [1, 2, 0, 4, 5, 6]],
        bonds=[[1, 0, 1]],
    )
    compare(ref, actual, xyz, [0, 0], False)
    from copy import deepcopy

    cases = [
        lambda x: x.update(id="other"),
        lambda x: x.update(ok=False, error="parser-exception"),
        lambda x: x["atoms"].pop(),
        lambda x: x["atoms"][0].__setitem__(0, 7),
        lambda x: x["atoms"][1].__setitem__(1, 0),
        lambda x: x["atoms"][0].__setitem__(2, 1),
        lambda x: x["atoms"][1].__setitem__(4, -5),
        lambda x: x["bonds"][0].__setitem__(0, 0),
        lambda x: x["bonds"][0].__setitem__(2, 2),
    ]
    for change in cases:
        broken = deepcopy(actual)
        change(broken)
        try:
            compare(ref, broken, xyz, [0, 0], False)
        except ValueError:
            continue
        raise ValueError("accepted damaged record")
    return len(cases)


def analyze(dest, candidate):
    from contextlib import ExitStack

    stats, sizes, failures = Counter(), Counter(), {}
    digest = hashlib.sha256()
    with ExitStack() as stack:
        files = ["requests", "reference", "response-1", "response-2"]
        streams = [stack.enter_context((dest / (f + ".jsonl")).open()) for f in files]
        audit = stack.enter_context((dest / "audit.jsonl").open("w"))
        for lines in zip(*streams, strict=True):
            request, ref, first, second = map(json.loads, lines)
            key = ref["id"]
            require(key == request["id"], "source alignment")
            try:
                positions, charges = sdf_fields(request, ref)
                missing = any(None in a[3:] for a in ref["atoms"])
                layout = missing and not any(any(p) for p in positions)
                a = compare(ref, first, positions, charges, layout)
                b = compare(ref, second, positions, charges, layout)
                require(a == b and (layout or first == second), "replay")
            except ValueError as e:
                raise ValueError(key + " " + str(e)) from e
            stats["records"] += 1
            digest.update((dump(a) + "\n").encode())
            if first["ok"]:
                n = len(ref["atoms"])
                sizes[
                    "empty"
                    if not n
                    else "1-20"
                    if n <= 20
                    else "21-50"
                    if n <= 50
                    else "51-100"
                    if n <= 100
                    else "101+"
                ] += 1
                stats["atoms"] += n
                stats["bonds"] += len(ref["bonds"])
                stats["parsed"] += 1
                stats["idealComplete"] += not missing
                stats["layout"] += layout
                stats["otherCoordinates"] += missing and not layout
                stats["missingCharge"] += any(x[2] is None for x in ref["atoms"])
            else:
                failures[key] = first["error"]
            audit.write(
                dump(
                    dict(id=key, ok=first["ok"], layout=layout, changed=first != second)
                )
                + "\n"
            )
    require(
        stats["records"] == 41857
        and failures == ({} if candidate else {"WUX": "parser-exception"}),
        "review changed outcomes",
    )
    return dict(
        stats=stats,
        atomCounts=sizes,
        failures=failures,
        compared=digest.hexdigest(),
        controls=controls(),
        sources=DIGESTS,
        gemmi=gemmi.__version__,
        inputs={
            f: sha(dest / f) for f in ["split.tsv", "requests.jsonl", "reference.jsonl"]
        },
    )


def main():
    import argparse
    import os
    import subprocess

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--candidate", type=Path, help="Require WUX to be repaired too")
    args = parser.parse_args()
    dest = args.output
    dest.mkdir(parents=True, exist_ok=False)
    reader = Path("validation/differential/CcdReader.java")
    pilot = Path("validation/java/target")
    jars = (pilot / "cp").read_text().strip().split(os.pathsep)
    pin = Path(jars[0])
    build = json.loads(Path("reports/local/build.json").read_text())
    require(sha(pin) == build["jar"], "stale library")
    library = args.candidate or pin
    cp = os.pathsep.join([str(dest), str(library), *jars[1:]])
    subprocess.run(
        ["javac", "-proc:none", "-Xlint:all", "-cp", cp, "-d", dest, reader],
        check=True,
        timeout=60,
    )
    cmd = ["java", "-Xmx2g", "-ea", "-cp", cp, "CcdReader"]
    subprocess.run([*cmd, "--self-test"], check=True, timeout=60)
    prepare(args.archives, dest)
    for index in (1, 2):
        with (
            (dest / "requests.jsonl").open("rb") as stream,
            (dest / f"response-{index}.jsonl").open("wb") as target,
            (dest / f"stderr-{index}").open("wb") as log,
        ):
            subprocess.run(
                cmd, stdin=stream, stdout=target, stderr=log, check=True, timeout=600
            )
    report = analyze(dest, args.candidate is not None)
    report.update(
        jar=sha(library),
        candidate=args.candidate is not None,
        reader=sha(reader),
        comparator=sha(Path(__file__)),
    )
    (dest / "summary.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    print(report["stats"], report["failures"])


if __name__ == "__main__":
    main()
