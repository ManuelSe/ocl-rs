"""Compare three local histidine preparations with and without nitrogen charge handling."""

from collections import Counter, defaultdict
import json
import sys
from pathlib import Path
from histidine_capture import conditions, label, digest, require
from zinc_compare import archive_data, evaluate, summarize, point


def contact_data(archive):
    tags = {}
    for s in (archive / "3HS4.pdb").read_text().splitlines():
        if (
            s.startswith("ATOM  ")
            and s[17:20] == "HIS"
            and int(s[22:26]) in (94, 96, 119)
            and s[12:16].strip() in ("ND1", "NE2", "CE1")
        ):
            tags[tuple(float(s[i : i + 8]) for i in (30, 38, 46))] = (
                int(s[22:26]),
                s[12:16].strip(),
            )
    require(len(tags) == 9, "ring sites")
    return tags


def inspect(protein, flags, frame, tags, prep):
    atoms, bonds = protein
    nb = [{} for _ in atoms]
    for i, j, w in bonds:
        require(0 <= i < len(atoms) and 0 <= j < len(atoms) and i != j and j not in nb[i], "link")
        nb[i][j] = nb[j][i] = w
    keys = {}
    hydrogen = set()
    mutable_bonds = set()
    coordinating = {(94, "NE2"), (96, "NE2"), (119, "ND1")}
    for i, a in enumerate(atoms):
        p = point(a, frame)
        if p in tags:
            require(tags[p] not in keys, "duplicate ring")
            keys[tags[p]] = i
    require(len(keys) == 9, "sites")
    require(
        [(r, k) for r, k, *_ in flags] == [(r, k) for r in (94, 96, 119) for k in ("ND1", "NE2")],
        "membership",
    )
    for residue, name, q, h, arom, metal, accept in flags:
        i = keys[residue, name]
        explicit = {j for j in nb[i] if atoms[j][0] == 1}
        require(
            atoms[i][:3] == [7, q, 0]
            and len(explicit) == h
            and sum(atoms[j][0] == 30 for j in nb[i]) == metal,
            "site graph",
        )
        require(all(nb[j] == {i: 1} for j in explicit), "hydrogen topology")
        carbon = keys[residue, "CE1"]
        require(atoms[carbon][:3] == [6, 0, 0] and nb[i].get(carbon) in (1, 2), "CE1")
        ligating = (residue, name) in coordinating
        if prep == "neutral":
            require(nb[i][carbon] == 1 + int(ligating), "neutral imine")
        metals = [w for j, w in nb[i].items() if atoms[j][0] == 30]
        require(metals == ([0] if prep == "detached" and ligating else []), "zinc topology")
        mutable_bonds.add(frozenset((i, carbon)))
        hydrogen.update(explicit)
    omit = {i for (r, k), i in keys.items() if k != "CE1"} | hydrogen
    graph_atoms = sorted(tuple(a) for i, a in enumerate(atoms) if i not in omit)
    links = []
    for i, j, w in bonds:
        if i in hydrogen or j in hydrogen:
            continue
        if frozenset((i, j)) in mutable_bonds:
            continue
        links.append((tuple(atoms[i][3:]), tuple(atoms[j][3:]), w))
    return graph_atoms, sorted(links)


def compare(archive, folder, previous, pair=None):
    tags = contact_data(archive)
    data = archive_data(archive)
    manifest = json.loads((folder / "captures.json").read_text())
    original = json.loads((previous / "captures.json").read_text())
    require(set(manifest["records"]) == set(map(label, conditions())), "inventory")
    require(
        all(
            original["inputs"][k] == manifest["inputs"][k]
            for k in ("3HS4.cif", "3HS4.pdb", "AZM.cif", "ZincPose.java", "ccd_sketch.py")
        ),
        "inputs",
    )
    for src in (
        Path(__file__).with_name("histidine_capture.py"),
        Path(__file__).resolve().parents[1] / "validation/ensembles/ZincPose.java",
        Path(__file__).with_name("ccd_sketch.py"),
        archive / "AZM.cif",
        archive / "3HS4.cif",
        archive / "3HS4.pdb",
        Path(__file__).resolve().parents[1] / "validation/ensembles/ZincPreparation.java",
    ):
        require(manifest["inputs"][src.name] == digest(src), "probe")
    selection = [(folder, args) for args in conditions()]
    manifests = {folder: manifest}
    if pair is not None:
        extra = json.loads((pair / "captures.json").read_text())
        added = [
            (build, *args[1:])
            for args in conditions()
            if args[0] == "pin"
            for build in ("parent", "fixed")
        ]
        require(
            extra["prior"] == digest(folder / "captures.json")
            and extra["inputs"] == manifest["inputs"]
            and extra["source"] == digest(Path(__file__).with_name("histidine_pair.py"))
            and set(extra["builds"]) == {"fixed", "parent"}
            and set(extra["records"]) == set(map(label, added)),
            "isolated comparison",
        )
        selection.extend((pair, args) for args in added)
        manifests[pair] = extra
    groups = defaultdict(list)
    records = {}
    features = {}
    unaffected = {}
    starting = {}
    for root, args in selection:
        build, prep, frame, charge, score, steps, flag, rep = args
        key = label(args)
        src = root / (key + ".jsonl")
        require(digest(src) == manifests[root]["records"][key], "capture")
        if flag == "da":
            require(
                digest(src) == manifests[root]["records"][label((*args[:-2], "ea", rep))],
                "assertions",
            )
            continue
        raw = src.read_bytes().splitlines(keepends=True)
        rows = list(map(json.loads, raw))
        require(rows[1][0] == "nitrogen", "diagnostics")
        _, start, standard, final = rows.pop(1)
        if build in {"pin", "combined"} and prep != "neutral":
            old = previous / (key + ".jsonl")
            require(
                digest(old) == original["records"][key]
                and old.read_bytes() == b"".join(raw[:1] + raw[2:]),
                "parent capture " + key,
            )
        row = evaluate(rows, args[:-2], data)
        require(row.get("missing") == 0 and row["site"]["native"] == {"ZN": 1}, "search")
        site = row["site"]
        require(
            (site["charge"], site["degree"]) == ((0, 3) if prep == "detached" else (2, 0)),
            "zinc preparation",
        )
        shared = label(args[:3])
        info = dict(initial=start, standard=standard, final=final, site=row["site"])
        require(features.setdefault(shared, info) == info, "preparation changed")
        if shared in starting:
            require(rows[1][1] == starting[shared][2], "receptor depends on query or search")
        if shared not in starting:
            starting[shared] = (start, standard, rows[1][1])
            other = inspect(rows[1][1], final, frame, tags, prep)
            if prep == "neutral":
                original_key = label((build, "isolated", frame))
                require(starting[original_key][:2] == (start, standard), "initial assignment")
                require(unaffected[original_key] == other, "unrelated receptor atom or link " + key)
                for r, k, q, h, aromatic, m, accept in final:
                    site = (r == 119) == (k == "ND1")
                    require(
                        q == m == 0 and aromatic and accept == site and h == int(not site),
                        "neutral ring",
                    )
            else:
                require(standard == final, "default mutation")
                unaffected[shared] = other
        categories = [build + "-" + prep, build + "-" + prep + "-" + score]
        if root == folder:
            categories.extend((prep, prep + "-" + score, prep + "-q" + str(charge)))
        for category in categories:
            groups[category].append(row["poses"])
        records[label(args[:-2])] = row["poses"]
    return dict(
        inputs=manifest["inputs"],
        builds={key: value for m in manifests.values() for key, value in m["builds"].items()},
        pair=digest(pair / "captures.json") if pair else None,
        manifest=digest(folder / "captures.json"),
        previous=digest(previous / "captures.json"),
        analysis=digest(Path(__file__)),
        reader=digest(Path(__file__).with_name("zinc_compare.py")),
        features=features,
        results={k: summarize(v) for k, v in groups.items()},
        cases=records,
    )


if __name__ == "__main__":
    print(json.dumps(compare(*map(Path, sys.argv[1:])), indent=2, sort_keys=True, allow_nan=False))
