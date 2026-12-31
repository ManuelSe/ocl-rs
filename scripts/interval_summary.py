"""Verify six PubChem development captures, partition overlap and wedge controls."""

import argparse
from collections import Counter
import json
import re
from pathlib import Path
import os
import subprocess
import tempfile

from pubchem_intervals import INTERVALS
from pubchem_split import require, sha
from pubchem_wedges import variants, read, verify, READER


def load(path):
    return json.loads(path.read_text())


def register(file, base, meta, seen):
    require(sha(file) == meta["manifest"], "manifest")
    last = base * 1000000
    counts = Counter()
    here = {}
    overlap = set()
    with file.open() as stream:
        for row in stream:
            cid, key, side, raw = row.rstrip().split("\t")
            require(last < int(cid) <= base * 1000000 + 500000, "CID range or order")
            last = int(cid)
            require(
                re.fullmatch("[0-9a-f]{128}", key + raw)
                and len(key) == 64
                and side == ("holdout" if int(key, 16) % 5 == 0 else "development"),
                "partition",
            )
            if key in seen:
                require(seen[key] == side, "group leakage")
                overlap.add(key)
            here[key] = side
            counts[side] += 1
    require(Counter(here.values()) == meta["groups"], "group count")
    require(
        all(counts[k] == meta["records"][k] for k in ("holdout", "development")), "record count"
    )
    seen.update(here)
    return Counter(here[k] for k in overlap)


def edits(path, file, marked):
    targets = {}
    with file.open() as stream:
        for row in stream:
            cid, n, *problems = row.split()
            require(
                problems == ["order"] and int(n) > 0 and cid not in targets, "unclassified discrepancy"
            )
            targets[cid] = int(n)
    require(sum(targets.values()) == marked, "annotation count")
    issues = {}
    if targets:
        with path.open() as stream:
            for line in stream:
                item = json.loads(line)
                key = item["id"]
                if key in targets:
                    t = item["mol"].splitlines()
                    start = 4 + int(t[3][:3])
                    changes = [
                        i
                        for i in range(start, start + int(t[3][3:6]))
                        if int(t[i][6:9]) == 2 and int(t[i][9:12]) in (1, 6)
                    ]
                    require(len(changes) == targets[key], "ambiguous double bonds")
                    issues[key] = (t, changes)
    require(issues.keys() == targets.keys(), "source disagreement")
    return issues


def collect(root, base, seen, shared, issues):
    folder = root / str(base)
    data = folder / "data"
    out = folder / "final"
    meta = load(data / "interval.json")
    require(
        (meta["lower"], meta["upper"]) == (base * 1000000 + 1, base * 1000000 + 500000), "bounds"
    )
    same = register(data / "manifest.tsv", base, meta, seen)
    for directory in (data, folder / "repeat"):
        require(load(directory / "interval.json") == meta, "repeat")
        for name, key in (("manifest.tsv", "manifest"), ("development.jsonl", "development")):
            require(sha(directory / name) == meta[key], "repeat " + key)
    cap = load(out / "capture.json")
    require(cap["interval"] == sha(data / "interval.json"), "interval")
    for field in ("binding", "builds"):
        require(shared.setdefault(field, cap[field]) == cap[field], field)
    graphs = load(out / "graph.json")
    obs = cap["measured"]["pin"]
    graph = graphs["pin"]
    require(set(graphs) == set(cap["measured"]) == set(shared["builds"]), "builds")
    for build in graphs:
        require(graphs[build] == graph and cap["measured"][build] == obs, "build difference")
        for mode in ("ea", "da"):
            name = f"{build}-{mode}.jsonl"
            require(
                sha(out / name) == obs["graph"] and sha(out / "sites" / name) == obs["stereo"],
                "capture",
            )
    require(
        graph["controls"] == 11 and sha(out / "pin.tsv") == graph["differences"], "graph controls"
    )
    require(sum(graph["counts"].values()) == meta["records"]["development"], "graph comparison")
    require(set(graph["counts"]) <= {"agree", "order"}, "additional graph differences")
    batch = edits(data / "development.jsonl", out / "pin.tsv", graph["marked"])
    require(len(batch) == graph["counts"].get("order", 0), "conflict count")
    issues.update(batch)
    sites = out / "sites"
    angles = out / "angles"
    check = load(angles / "results.json")
    parity = load(angles / "parity.json")
    hashes = shared["binding"]
    require(
        check["comparator"] == hashes["pubchem_angles.py"]
        and parity["comparator"] == hashes["pubchem_parity.py"],
        "comparators",
    )
    require(
        check["sites"] == parity["sites"] == sha(angles / "sites.jsonl")
        and parity["mismatches"] == sha(angles / "parity.tsv"),
        "site traces",
    )
    require(check["capture"] == obs["stereo"], "stereo")
    selection = load(sites / "select.json")
    require(selection == check["selection"] and selection["split"] == cap["interval"], "selection")
    for key in ("predictions", "requests"):
        require(sha(sites / (key + ".jsonl")) == selection[key], "selection binding")
    n = sum(selection["counts"].get(k, 0) for k in ("shell1", "shell2"))
    for table in (check["angular"], check["radial"], check["states"], parity["counts"]):
        require(sum(table.values()) == n, "stereo accounting")
    return dict(
        interval=cap["interval"],
        split=meta,
        overlap=same,
        observations=obs,
        graph=graph,
        centres=check,
        parity=parity,
    )


def aggregate(rows):
    result = {
        k: Counter()
        for k in ("records", "graphs", "selection", "radial", "angular", "parity", "states")
    }
    for row in rows.values():
        result["records"].update(row["split"]["records"])
        result["graphs"].update(row["graph"]["counts"])
        result["selection"].update(row["centres"]["selection"]["counts"])
        for k in ("radial", "angular", "states"):
            result[k].update(row["centres"][k])
        result["parity"].update(row["parity"]["counts"])
    return result


def summarize(first, root, libs, gson):
    initial = load(Path("reports/pubchem.json"))
    require(initial["split"] == load(first / "split.json"), "initial split")
    seen = {}
    register(first / "manifest.tsv", 0, initial["split"], seen)
    shared = dict(builds={key: sha(lib) for key, lib in libs.items()})
    require(shared["builds"] == initial["java"]["builds"], "library binding")
    issues = {}
    rows = {str(k): collect(root, k, seen, shared, issues) for k in INTERVALS}
    paths = [
        *Path(__file__).parent.glob("pubchem*.py"),
        READER,
        Path("validation/differential/PubchemCentres.java"),
        gson,
    ]
    require({f.name for f in paths} == shared["binding"].keys(), "source set")
    for key, value in shared["binding"].items():
        if key.endswith(".jar"):
            path = gson
        else:
            path = (
                Path(__file__).with_name(key)
                if key.endswith(".py")
                else Path("validation/differential") / key
            )
        require(path.name == key and sha(path) == value, "source " + key)
    captures = {}
    if issues:
        items = list(variants(issues))
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(
                [
                    "javac",
                    "-proc:none",
                    "-cp",
                    os.pathsep.join(map(str, (libs["pin"], gson))),
                    "-d",
                    tmp,
                    READER,
                ],
                check=True,
                timeout=60,
            )
            for build, lib in libs.items():
                result = read(items, lib, gson, Path(tmp))
                verify(items, result)
                path = Path(tmp) / "capture"
                path.write_bytes(result)
                captures[build] = sha(path)
    totals = aggregate(rows)
    require(
        totals["records"]["development"] == 1071596 and totals["records"]["holdout"] == 265698,
        "cohort",
    )
    require(totals["angular"] == {"agree": 902951, "undefined": 33}, "angle outcomes")
    require(
        {k: len(e) for k, (_, e) in issues.items()} == {"25021825": 3, "25041364": 3},
        "source conflicts",
    )
    return dict(
        **shared,
        shards=rows,
        new=totals,
        groupsIncludingInitial=Counter(seen.values()),
        conflicts={k: len(e) for k, (_, e) in issues.items()},
        controls=captures,
        script=sha(Path(__file__)),
        partition=sha(Path("scripts/ccd.py")),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("first", "root", "gson", "pin", "master", "combined"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    print(
        json.dumps(
            summarize(
                opt.first,
                opt.root,
                {k: getattr(opt, k) for k in ("pin", "master", "combined")},
                opt.gson,
            ),
            sort_keys=True,
            indent=2,
        )
    )
