"""Capture fresh-process searches for two coordinate frames of the 3PTB example."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
from pathlib import Path
import subprocess

from crystal_pose import source, digest, require


def conditions():
    return product(
        ("pin", "master", "combined", "parent", "ordered", "union"),
        ("default", "detached"),
        ("cif", "pdb"),
        (0, 1),
        ("CHEMPLP", "IDOSCORE"),
        (0, 12),
        ("ea", "da"),
        (1, 2),
    )


def label(args):
    return "-".join(map(str, args))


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
    expected = json.loads(Path("reports/pubchem.json").read_text())["java"]["builds"]
    expected["combined"] = "f72e3a92b3518ac33cde291560b449f665d7971dc795243add6f770c2f09bb7c"
    expected.update(
        parent="3561d4f61f2a113dcd357ba117582921faa7184aea563f710b74d28fae8a3a7b",
        ordered="440558cac64b7c4818be1dc1404f53fcaaeea0fb3af399129c2274d4a07ebfaf",
        union="96852ba541c7c4f5c1b36b1edd6a1e545e9b715ce28c33e2400e5253ed1514c1",
    )
    require(start["builds"] == expected, "build selection")
    out.mkdir(parents=True)
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, (libs["pin"], gson))),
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
    require(len(records) == 768 and start == binding(), "binding")
    (out / "captures.json").write_text(
        json.dumps(dict(**start, records=records), indent=2, sort_keys=True) + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in (
        "archive",
        "out",
        "gson",
        "pin",
        "master",
        "combined",
        "parent",
        "ordered",
        "union",
    ):
        cli.add_argument(name, type=Path)
    cli.add_argument("--workers", type=int, default=3)
    args = cli.parse_args()
    capture(
        args.archive,
        args.out,
        args.gson,
        {k: getattr(args, k) for k in ("pin", "master", "combined", "parent", "ordered", "union")},
        args.workers,
    )
