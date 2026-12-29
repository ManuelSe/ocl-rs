"""Probe ring shortcuts using only the pinned CCD development projection."""

import argparse
import json
import os
import subprocess
from collections import Counter
from pathlib import Path

from common import jar, loads, pilot, read, require, sha, write

SOURCE = Path("validation/differential/CcdShortcuts.java")
FIELDS = "cycles shortcut missed falsePositive maximum reported rotated changed".split()


def inputs(path):
    expected = read("reports/ccd.json")["inputs"]["reference.jsonl"]
    require(sha(path) == expected, "wrong CCD development projection")
    with path.open() as stream:
        ids = [loads(line)["id"] for line in stream]
    require(len(ids) == len(set(ids)) == 41857, "CCD identifiers")
    return ids


def observe(path, ids, library, directory):
    directory.mkdir(parents=True, exist_ok=False)
    _, *deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    cp = os.pathsep.join([str(directory), str(library), *deps])
    subprocess.run(
        ["javac", "-proc:none", "-cp", cp, "-d", directory, SOURCE], check=True
    )
    start = 0
    output = directory / "observed.jsonl"
    with output.open("x") as capture:
        while start < len(ids):
            command = [
                "java",
                "-ea",
                "-Xmx1g",
                "-cp",
                cp,
                "CcdShortcuts",
                path,
                str(start),
            ]
            with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as proc:
                for line in proc.stdout:
                    require(loads(line)[0] == ids[start], "wrong worker order")
                    capture.write(line)
                    start += 1
                if proc.wait() == 124:
                    require(start < len(ids), "timeout after last record")
                    print("timeout", ids[start], flush=True)
                    print(json.dumps([ids[start], "timeout"]), file=capture, flush=True)
                    start += 1
                else:
                    require(proc.returncode == 0 and start == len(ids), "worker failed")
    return output


def validate(row):
    require(isinstance(row, dict) and set(row) == set(FIELDS), "missing ring field")
    require(all(type(n) is int and n >= 0 for n in row.values()), "invalid ring count")
    count = row["cycles"]
    require(row["missed"] <= row["shortcut"] <= count, "shortcut count")
    require(row["falsePositive"] <= count - row["shortcut"], "extra shortcuts")
    require(6 * count <= row["rotated"] <= 200 * count, "cycle traversals")
    require(row["rotated"] % 2 == 0 and row["changed"] <= row["rotated"], "rotations")
    for name in ("maximum", "reported"):
        require(row[name] == 0 or 3 <= row[name] <= 100, "ring size")
    if not row["missed"] and not row["falsePositive"]:
        require(row["maximum"] == row["reported"], "inconsistent maximum")


def summarize(ids, path):
    totals = [Counter(), Counter()]
    changes = Counter()
    timeouts = []
    with path.open() as stream:
        for key, line in zip(ids, stream, strict=True):
            record = loads(line)
            require(isinstance(record, list) and record[0] == key, "CCD order")
            if record == [key, "timeout"]:
                timeouts.append(key)
                continue
            require(len(record) == 3, "missing atom order")
            _, a, b = record
            bad = False
            for item, counts in zip((a, b), totals):
                validate(item)
                counts.update(
                    {n: item[n] for n in FIELDS if n not in ("maximum", "reported")}
                )
                counts["cyclic"] += item["cycles"] > 0
                counts["capacity"] += item["cycles"] >= 1024
                counts["anyMiss"] += item["missed"] > 0
                counts["anyChange"] += item["changed"] > 0
                counts["wrongMaximum"] += item["maximum"] != item["reported"]
                bad |= item["maximum"] != item["reported"]
            changes["eitherWrong"] += bad
            changes["eitherChanged"] += bool(a["changed"] or b["changed"])
            if a["maximum"] != b["maximum"] and min(a["cycles"], b["cycles"]) >= 1024:
                changes["maximumAtCapacity"] += 1
            for name in ("maximum", "reported", "cycles"):
                changes[name] += a[name] != b[name]
    return dict(
        records=len(ids),
        completed=len(ids) - len(timeouts),
        timeouts=timeouts,
        original=totals[0],
        reversed=totals[1],
        paired=changes,
        capture=sha(path),
    )


def controls():
    clean = dict(zip(FIELDS, [3, 1, 0, 0, 4, 4, 24, 0]))
    validate(clean)
    broken = [
        {**clean, "missed": 2},
        {**clean, "reported": 5},
        {**clean, "changed": 25},
        {**clean, "rotated": 17},
        {**clean, "falsePositive": True},
        {**clean, "cycles": -1},
        {k: v for k, v in clean.items() if k != "missed"},
    ]
    for record in broken:
        try:
            validate(record)
        except ValueError:
            continue
        raise AssertionError("malformed result accepted")
    return len(broken)


def retry(path, ids, library, directory, key):
    """Keep a slower one-record diagnostic separate from the measured sweep."""
    require(key in ids, "unknown development ID")
    directory.mkdir(parents=True, exist_ok=False)
    _, *deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    cp = os.pathsep.join([str(directory), str(library), *deps])
    subprocess.run(
        ["javac", "-proc:none", "-cp", cp, "-d", directory, SOURCE], check=True
    )
    proc = subprocess.run(
        [
            "java",
            "-ea",
            "-Xmx1g",
            "-cp",
            cp,
            "CcdShortcuts",
            path,
            str(ids.index(key)),
            "retry",
        ],
        text=True,
        stdout=subprocess.PIPE,
        timeout=120,
    )
    require(proc.returncode in (0, 124), "retry failed")
    capture = directory / "observed.jsonl"
    capture.write_text(
        json.dumps([key, "timeout"]) + "\n" if proc.returncode else proc.stdout
    )
    return capture


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jar", type=Path, default=jar)
    parser.add_argument("--retry", metavar="CCD_ID")
    args = parser.parse_args()
    ids = inputs(args.reference)
    library = sha(args.jar)
    if args.retry is None:
        capture = observe(args.reference, ids, args.jar, args.output)
    else:
        capture = retry(args.reference, ids, args.jar, args.output, args.retry)
        ids = [args.retry]
    require(library == sha(args.jar), "changed library")
    summary = summarize(ids, capture)
    summary.update(
        seconds=90 if args.retry else 10,
        source=sha(SOURCE),
        script=sha(__file__),
        library=library,
        inputs=sha(args.reference),
        controls=controls(),
    )
    write(args.output / "summary.json", summary)
    print(summary)


if __name__ == "__main__":
    main()
