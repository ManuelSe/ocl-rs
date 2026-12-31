"""Repeat the histidine panel on the parent and the nitrogen change alone."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import json
import subprocess
import sys

from histidine_capture import conditions, digest, label, require


def repeat(archive, previous, out, gson, parent, fixed):
    prior = json.loads((previous / "captures.json").read_text())
    libs = dict(parent=parent, fixed=fixed)
    code = Path(__file__).resolve()
    probes = code.parents[1] / "validation/ensembles"
    files = [
        probes / "ZincPose.java",
        probes / "ZincPreparation.java",
        gson,
        archive / "AZM.cif",
        archive / "3HS4.pdb",
        archive / "3HS4.cif",
        code.with_name("ccd_sketch.py"),
        code.with_name("histidine_capture.py"),
    ]

    def binding():
        return dict(
            inputs={p.name: digest(p) for p in files},
            builds={k: digest(p) for k, p in libs.items()},
            source=digest(code),
            prior=digest(previous / "captures.json"),
        )

    start = binding()
    require(start["inputs"] == prior["inputs"], "changed study")
    require(
        start["builds"]
        == dict(
            parent="3561d4f61f2a113dcd357ba117582921faa7184aea563f710b74d28fae8a3a7b",
            fixed="b53d3200b074d63e0493ea82ec542409647301440d16e0a2d01d77183ba5ebe7",
        ),
        "test jars",
    )
    out.mkdir(parents=True)
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, (parent, gson))),
            "-d",
            out,
            *files[:2],
        ],
        check=True,
        timeout=60,
    )

    def run(args):
        build, prep, frame, charge, score, steps, flag, rep = args
        key = label(args)
        src = out / (key + ".jsonl")
        cp = os.pathsep.join(map(str, (out, libs[build], gson)))
        with (out / (key + ".log")).open("xb") as log:
            subprocess.run(
                [
                    "java",
                    "-" + flag,
                    "-XX:ActiveProcessorCount=2",
                    "-Xmx2g",
                    "-cp",
                    cp,
                    "ZincPreparation",
                    archive / ("3HS4." + frame),
                    str(charge),
                    score,
                    str(steps),
                    src,
                    prep,
                ],
                check=True,
                timeout=240,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        return key, digest(src)

    args = [(build, *row[1:]) for row in conditions() if row[0] == "pin" for build in libs]
    with ThreadPoolExecutor(2) as pool:
        records = dict(pool.map(run, args))
    require(len(records) == 192 and start == binding(), "pair binding")
    (out / "captures.json").write_text(
        json.dumps(dict(**start, records=records), indent=2, sort_keys=True) + "\n"
    )


if __name__ == "__main__":
    repeat(*map(Path, sys.argv[1:]))
