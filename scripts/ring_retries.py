"""Long, isolated replays of the seven previously unresolved CCD records."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import itertools
import subprocess
import time

import ccd_shortcuts as original
from common import Path, run, require, sha, loads, write
from ccd_ring_lists import build
from tempfile import TemporaryDirectory

PROBE = Path("validation/differential/SingleRingOrder.java")
KEYS = ("JGH", "60C", "A1JAD", "C8L", "CWO", "GXW", "OSW")
LIMIT = 600


def attempt(work):
    key, order, name, cp, raw = work
    start = time.monotonic()
    try:
        data = subprocess.run(
            [
                "java",
                "-ea",
                "-Xmx1g",
                "-XX:ActiveProcessorCount=1",
                "-cp",
                cp,
                "SingleRingOrder",
                key,
                str(order).lower(),
            ],
            check=True,
            input=raw,
            text=True,
            stdout=subprocess.PIPE,
            timeout=LIMIT,
        )
        answer = loads(data.stdout)
        original.validate(answer)
    except subprocess.TimeoutExpired:
        answer = "timeout"
    print(key, order, name, round(time.monotonic() - start, 2), answer, flush=True)
    return key, order, name, answer


def compare(records):
    answers = {}
    totals = Counter()
    for key, order, name, answer in records:
        require(
            type(order) is bool and (key, order, name) not in answers,
            "duplicate or malformed row",
        )
        if answer != "timeout":
            original.validate(answer)
            totals[name] += 1
        answers[key, order, name] = answer
    require(
        set(answers) == set(itertools.product(KEYS, (False, True), ("pin", "guard"))),
        "incomplete retries",
    )
    for key, order in itertools.product(KEYS, (False, True)):
        pin = answers[key, order, "pin"]
        guarded = answers[key, order, "guard"]
        if pin != "timeout":
            require(pin == guarded, "changed observation for " + key)
    return totals


def study(source, out):
    original.inputs(source)
    out.mkdir(parents=True, exist_ok=False)
    rows = {}
    with source.open() as stream:
        for line in stream:
            key = loads(line)["id"]
            if key in KEYS:
                rows[key] = line
    require(set(rows) == set(KEYS), "missing input")
    with TemporaryDirectory() as workdir:
        folder = Path(workdir)
        reference, guard, overlay = build(folder)
        run("javac", "-proc:none", "-cp", reference, "-d", folder, PROBE)
        by_name = {"pin": reference, "guard": guard}
        work = [
            (key, order, name, by_name[name], rows[key])
            for key, order, name in itertools.product(KEYS, (False, True), by_name)
        ]
        with ThreadPoolExecutor(max_workers=4) as pool:
            records = list(pool.map(attempt, work))
    summary = compare(records)
    write(
        out / "summary.json",
        dict(source=sha(source), seconds=LIMIT, overlay=overlay, summary=summary),
    )
    write(out / "observed.json", records)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    study(args.source, args.out)
