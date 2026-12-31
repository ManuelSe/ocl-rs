"""Capture development records only. Compare the two Java assertion settings."""

import argparse
import json
import os
from pathlib import Path
import subprocess

from pubchem_split import SOURCE, dump, require, sha

READER = Path("validation/differential/CcdReader.java")


def capture(folder, output, jar, gson):
    bindings = dict(library=sha(jar), reader=sha(READER), gson=sha(gson))
    split = json.loads((folder / "split.json").read_text())
    require(
        split["source"] == SOURCE
        and sha(folder / "manifest.tsv") == split["manifest"]
        and sha(folder / "development.jsonl") == split["development"],
        "source binding",
    )
    require(sha(folder / "split.json") == SPLIT, "partition binding")
    output.mkdir(parents=True, exist_ok=False)
    cp = os.pathsep.join(map(str, (output, jar, gson)))
    subprocess.run(["javac", "-proc:none", "-cp", cp, "-d", output, READER], check=True, timeout=60)
    run = ["java", "-Xmx512m", "-XX:ActiveProcessorCount=2", "-cp", cp]
    subprocess.run([*run, "-ea", "CcdReader", "--self-test"], check=True, timeout=60)
    hashes = []
    for flag in ("-ea", "-da"):
        target = output / f"capture{flag}.jsonl"
        with (folder / "development.jsonl").open("rb") as data, target.open("xb") as result, (
            output / f"capture{flag}.log"
        ).open("xb") as log:
            subprocess.run(
                [*run, flag, "CcdReader"],
                stdin=data,
                stdout=result,
                stderr=log,
                check=True,
                timeout=3600,
            )
        hashes.append(sha(target))
        print(flag, hashes[-1], flush=True)
    require(hashes[0] == hashes[1], "assertion modes differ")
    require(bindings == dict(library=sha(jar), reader=sha(READER), gson=sha(gson)), "build changed")
    require(sha(folder / "development.jsonl") == split["development"], "input changed")
    (output / "capture.json").write_text(
        dump(dict(**bindings, capture=hashes[0], split=SPLIT)) + "\n"
    )


SPLIT = "c1080ccf05898d62ba9a93f2c161b78f0171f496c2d65482676846957bdcba40"

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("folder", "output", "jar", "gson"):
        cli.add_argument(arg, type=Path)
    args = cli.parse_args()
    capture(**vars(args))
