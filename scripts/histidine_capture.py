"""Capture fresh-process searches for three receptor preparations of the 3HS4 example."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
from pathlib import Path
import subprocess

from ccd_sketch import digest, require


def conditions():
    return product(
        ("pin", "nitrogen", "combined"),
        ("detached", "isolated", "neutral"),
        ("cif", "pdb"),
        (0, -1),
        ("CHEMPLP", "IDOSCORE"),
        (0, 12),
        ("ea", "da"),
        (1,),
    )


def label(args):
    return "-".join(map(str, args))


def capture(archive, out, gson, libs, workers):
    code = Path(__file__).resolve()
    probe = code.parents[1] / "validation/ensembles/ZincPose.java"
    prep = probe.with_name("ZincPreparation.java")
    files = {ext: archive / f"3HS4.{ext}" for ext in ("cif", "pdb")}

    def binding():
        return dict(
            inputs={
                p.name: digest(p)
                for p in [
                    code,
                    probe,
                    prep,
                    gson,
                    archive / "AZM.cif",
                    Path("scripts/ccd_sketch.py"),
                    *files.values(),
                ]
            },
            builds={k: digest(p) for k, p in libs.items()},
        )

    start = binding()
    expected = dict(
        pin="e11b6207c78d1548bc5b8e71e95fbf02a7e744caaa0101fcb793a0a7955cdced",
        nitrogen="145e6be9c682a313ba09ef49db8c083abe47720eaab79bc381e9a06ac2858a55",
        combined="4139889d8cb9ac54ebfeae21c4aaf85183b57b7100e87c3f62385f03e440f000",
    )
    require(
        all(
            start["inputs"][k] == v
            for k, v in {
                "AZM.cif": "9afddb10dce8ffc0a481c46ee659eae0adfc75e42eb92388a5d4165d49ec7445",
                "3HS4.cif": "84e006ac301979de150f351fdc235a97ba73bffec8514dfe6c96447517da91d6",
                "3HS4.pdb": "318c38f8cac9a06b3a42f9f9b1017421668f895621300b8d20abb3cdb254b6bb",
            }.items()
        ),
        "archive",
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
            prep,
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
                    "ZincPreparation",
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
    require(len(records) == 288 and start == binding(), "binding")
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
        "nitrogen",
        "combined",
    ):
        cli.add_argument(name, type=Path)
    cli.add_argument("--workers", type=int, default=3)
    args = cli.parse_args()
    capture(
        args.archive,
        args.out,
        args.gson,
        {k: getattr(args, k) for k in ("pin", "nitrogen", "combined")},
        args.workers,
    )
