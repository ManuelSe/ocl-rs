"""Isolate the same L-BFGS change in two pairs of fresh 3PTB searches."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from redock_capture import conditions as original_schedule, label
import json
import os
from pathlib import Path
import subprocess

from crystal_pose import source, digest, require


BUILDS = {
    "parent": "3561d4f61f2a113dcd357ba117582921faa7184aea563f710b74d28fae8a3a7b",
    "fixed": "bfe28cf58740dd28dc91be7906a759a4d4b03d66839c38f051f32bdf2acd2931",
    "before": "1089f28c3be52303e1215006dcebebb77535f561c22eb6aaf82828c074c660d3",
    "after": "5f54bbb2c3da6e75f5f6c49b04fa2fe60193d0d12b5edcf8ae2de71ef8db3e1c",
}


def conditions():
    for row in original_schedule():
        if row[0] == "parent":
            for key in BUILDS:
                yield (key, *row[1:])


def capture(archive, out, gson, libs, workers):
    code = Path(__file__).resolve()
    probe = code.parents[1] / "validation/ensembles/Redock.java"
    files = {ext: archive / f"3PTB.{ext}" for ext in ("cif", "pdb")}
    source(files["pdb"], files["cif"])

    def binding():
        return dict(
            inputs={
                p.name: digest(p)
                for p in [
                    code,
                    Path("scripts/redock_capture.py"),
                    code.parents[1] / "docs/line-docking-plan.md",
                    probe,
                    gson,
                    Path("scripts/crystal_pose.py"),
                    Path("scripts/ccd_sketch.py"),
                    *files.values(),
                ]
            },
            builds={k: digest(p) for k, p in libs.items()},
        )

    start = binding()
    expected = BUILDS
    require(start["builds"] == expected, "build selection")
    out.mkdir(parents=True)
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, (libs["parent"], gson))),
            "-d",
            out,
            probe,
        ],
        check=True,
        timeout=60,
    )

    def run(args):
        build, extraction, frame, charge, score, steps, mode, rep = args
        name = label(args)
        path = out / (name + ".jsonl")
        cp = os.pathsep.join(map(str, (out, libs[build], gson)))
        with (out / (name + ".log")).open("xb") as log:
            p = subprocess.run(
                [
                    "java",
                    "-" + mode,
                    "-XX:ActiveProcessorCount=2",
                    "-Xmx2g",
                    "-cp",
                    cp,
                    "Redock",
                    files[frame],
                    str(charge),
                    score,
                    str(steps),
                    path,
                    extraction,
                ],
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=240,
            )
        require(p.returncode == 0, name)
        return name, digest(path)

    with ThreadPoolExecutor(workers) as pool:
        records = dict(pool.map(run, conditions()))
    require(len(records) == 512 and start == binding(), "binding")
    (out / "captures.json").write_text(
        json.dumps(dict(**start, records=records), indent=2, sort_keys=True) + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "out", "gson", *BUILDS):
        cli.add_argument(name, type=Path)
    cli.add_argument("--workers", type=int, default=3)
    args = cli.parse_args()
    capture(args.archive, args.out, args.gson, {k: getattr(args, k) for k in BUILDS}, args.workers)
