"""Collect the Java site labels with and without assertions in three builds."""

import argparse
import json
import os
from pathlib import Path
import subprocess

from pubchem_angles import compare
from pubchem_capture import SPLIT
from pubchem_split import sha, require, dump

PROBE = Path("validation/differential/PubchemCentres.java")


def replay(source, library, gson, target, name):
    cp = os.pathsep.join(map(str, (target, library, gson)))
    hashes = []
    for flag in ("ea", "da"):
        path = target / f"{name}-{flag}.jsonl"
        with source.open("rb") as data, path.open("xb") as capture, (
            target / f"{name}-{flag}.log"
        ).open("xb") as stderr:
            subprocess.run(
                [
                    "java",
                    "-" + flag,
                    "-Xmx512m",
                    "-XX:ActiveProcessorCount=2",
                    "-cp",
                    cp,
                    "PubchemCentres",
                ],
                check=True,
                stdin=data,
                stdout=capture,
                stderr=stderr,
                timeout=1800,
            )
        hashes.append(sha(path))
    require(hashes[0] == hashes[1], "assertion modes differ")
    return hashes[0]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("selected", "out", "gson", "pin", "master", "combined"):
        cli.add_argument(arg, type=Path)
    opt = cli.parse_args()
    meta = json.loads((opt.selected / "select.json").read_text())
    source = opt.selected / "requests.jsonl"
    require(meta["split"] == SPLIT and sha(source) == meta["requests"], "site inputs")
    require(sha(opt.selected / "predictions.jsonl") == meta["predictions"], "site predictions")
    libraries = {name: getattr(opt, name) for name in ("pin", "master", "combined")}
    versions = {k: sha(v) for k, v in libraries.items()}
    cp = os.pathsep.join(map(str, (opt.pin, opt.gson)))
    subprocess.run(
        ["javac", "-proc:none", "-cp", cp, "-d", opt.selected, PROBE], check=True, timeout=60
    )
    for name, library in libraries.items():
        print(name, replay(source, library, opt.gson, opt.selected, name), flush=True)
    require(versions == {k: sha(v) for k, v in libraries.items()}, "library changed")
    compare(opt.selected, opt.out)
    (opt.out / "java.json").write_text(
        dump(dict(probe=sha(PROBE), gson=sha(opt.gson), builds=versions)) + "\n"
    )


if __name__ == "__main__":
    main()
