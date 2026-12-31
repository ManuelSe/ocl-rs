"""Bind the source checks and the six ring-labelled reaction captures to one report."""

from concurrent.futures import ThreadPoolExecutor
import argparse
import json
import os
from pathlib import Path
import subprocess

import grant_check
import grant_compare
import grant_stereo
import grant_rings
from grant_stereo import require, sha


def read(path):
    return json.loads(path.read_text())


def capture(root, out, libs):
    here = Path(__file__).resolve()
    probe = here.parents[1] / "validation/differential/GrantStereo.java"
    sources = [
        probe,
        here,
        *(Path(m.__file__) for m in (grant_check, grant_compare, grant_stereo, grant_rings)),
        Path("scripts/ccd.py"),
    ]

    def binding():
        return dict(
            sources={s.name: sha(s) for s in sources}, builds={k: sha(v) for k, v in libs.items()}
        )

    bound = binding()
    require(bound["builds"] == read(Path("reports/grant-ring-builds.json")), "builds")
    data = root / "data"
    manifest = read(data / "manifest.json")
    require(
        manifest["source"] == grant_stereo.SOURCE
        and manifest["selector"] == bound["sources"]["grant_rings.py"],
        "source",
    )

    def verify():
        for folder in (data, root / "repeat"):
            require(read(folder / "manifest.json") == manifest, "split")
            for name, key in (("inputs.tsv", "inputs"), ("expected.jsonl", "expectations")):
                require(sha(folder / name) == manifest[key], "data")
        require(binding() == bound, "changed inputs")

    verify()
    out.mkdir(parents=True)
    grant_check.check(data, out / "rdkit.json")
    subprocess.run(
        ["javac", "-proc:none", "-cp", libs["pin"], "-d", out, probe], check=True, timeout=60
    )

    def run(build):
        cp = os.pathsep.join(map(str, (out, libs[build])))
        hashes = []
        for flag in ("-ea", "-da"):
            file = out / (build + flag + ".tsv")
            with (data / "inputs.tsv").open("rb") as source, file.open("xb") as obs, (
                out / (build + flag + ".err")
            ).open("xb") as err:
                subprocess.run(
                    [
                        "java",
                        flag,
                        "-XX:ActiveProcessorCount=2",
                        "-Xmx512m",
                        "-cp",
                        cp,
                        "GrantStereo",
                    ],
                    stdin=source,
                    stdout=obs,
                    stderr=err,
                    check=True,
                    timeout=1200,
                )
            hashes.append(sha(file))
            print(build, flag, hashes[-1], flush=True)
        require(hashes[0] == hashes[1], "assertion modes")
        grant_compare.compare(data, file, out / (build + ".tsv"))
        result = read(out / (build + ".json"))
        require(result["observations"] == hashes[0], "capture")
        return result

    with ThreadPoolExecutor(2) as pool:
        results = dict(zip(libs, pool.map(run, libs), strict=True))
    verify()
    report = dict(
        **bound, selection=manifest, independent=read(out / "rdkit.json"), outcomes=results
    )
    (out / "summary.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    expected = {
        f"{phase}/{role}/match": 22856
        for phase in ("separate", "roundtrip", "default")
        for role in ("left", "right")
    }
    require(
        manifest["counts"]["selected"] == 17333 and sum(manifest["changes"].values()) == 22856,
        "panel",
    )
    for build, value in results.items():
        require(
            value["counts"] == expected and (out / (build + ".tsv")).stat().st_size == 0,
            "disagreement " + build,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("root", "out", "pin", "master", "combined"):
        cli.add_argument(key, type=Path)
    opt = cli.parse_args()
    capture(opt.root, opt.out, {k: getattr(opt, k) for k in ("pin", "master", "combined")})
