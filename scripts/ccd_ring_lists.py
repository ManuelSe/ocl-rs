"""Compare ordered projection cycles before and after the ring-005 guard."""

import argparse
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import ccd_shortcuts as base
from common import jar, loads, lock, pilot, read, require, run, sha, up, write
from cycle_inventory import analyze
from ring_walk import controls

PROBE = Path("validation/differential/CcdRingLists.java")
SOURCE = Path("src/main/java/com/actelion/research/chem/RingCollection.java")


def build(folder):
    deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    require(Path(deps[0]).resolve() == jar.resolve(), "wrong classpath")
    cp = os.pathsep.join([str(folder), *deps])
    run("javac", "-proc:none", "-cp", cp, "-d", folder, base.SOURCE, PROBE)
    pin = run(
        "git",
        "-C",
        up,
        "show",
        lock["sha"] + ":" + str(SOURCE),
        capture_output=True,
        text=True,
    ).stdout
    require(pin == (up / SOURCE).read_text(), "source drift")
    old = "if (candidate == atom1 && current > 1) {"
    require(pin.count(old) == 1, "unexpected closure")
    source = folder / SOURCE.name
    source.write_text(
        pin.replace(
            old,
            """if (candidate == atom1) {
                if (current == 1) continue;""",
        )
    )
    overlay = folder / "guard"
    run("javac", "-proc:none", "-cp", jar, "-d", overlay, source)
    return cp, str(overlay) + os.pathsep + cp, sha(source)


def capture(cp, source, path):
    with source.open("rb") as data, path.open("xb") as out:
        run(
            "java",
            "-ea",
            "-Xmx1g",
            "-XX:ActiveProcessorCount=2",
            "-cp",
            cp,
            "CcdRingLists",
            stdin=data,
            stdout=out,
            timeout=900,
        )


def compare(ids, omitted, original, guarded):
    require(omitted <= set(ids), "unknown exclusions")
    with original.open("rb") as first, guarded.open("rb") as second:
        for key, line in zip(ids, second, strict=True):
            require(loads(line)[0] == key, "unexpected ID")
            if key not in omitted:
                require(next(first, None) == line, "ordered rings changed for " + key)
        require(next(first, None) is None, "extra pin row")
    return len(ids) - len(omitted)


def study(source, folder):
    ids = base.inputs(source)
    prior = read("reports/ccd-rings-pin.json")
    library = sha(jar)
    require(
        prior["inputs"] == sha(source) and prior["library"] == library,
        "mismatched development study",
    )
    omitted = set(prior["timeouts"])
    require(len(ids) - len(omitted) == prior["completed"], "pin count")
    folder.mkdir(exist_ok=False, parents=True)
    first = folder / "pin.jsonl"
    second = folder / "guard.jsonl"
    with TemporaryDirectory() as name:
        work = Path(name)
        cp, alternative, guard = build(work)
        limited = work / "input.jsonl"
        with source.open("rb") as rows, limited.open("wb") as output:
            for key, raw in zip(ids, rows, strict=True):
                if key not in omitted:
                    output.write(raw)
        capture(cp, limited, first)
        capture(alternative, source, second)
    count = compare(ids, omitted, first, second)
    controls()
    report = analyze(source, second)
    report.update(
        pinCapture=sha(first),
        library=library,
        pairs=count,
        omittedOnPin=sorted(omitted),
        probe=sha(PROBE),
        overlay=guard,
    )
    require(library == sha(jar), "reference changed")
    write(folder / "summary.json", report)
    print(count, report["totals"], len(report["threshold"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    study(args.source, args.folder)
