"""Replay the patent geometry panel against the three bound OCL builds."""

import argparse
import json
import os
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor
import grant_geometry
import alkene_compare
from grant_alkenes import sha, require, SOURCE


def capture(root, out, libs):
    here = Path(__file__).resolve()
    data = root / "data"
    meta = json.loads((data / "manifest.json").read_text())
    sources = [
        here.parent / f"{name}.py"
        for name in (
            "grant_stereo",
            "grant_alkenes",
            "grant_geometry",
            "alkene_compare",
            "alkene_capture",
        )
    ]
    probe = here.parents[1] / "validation/differential/GrantAlkenes.java"
    sources.extend([probe, Path("scripts/ccd.py")])

    def binding():
        return dict(
            inputs={p.name: sha(p) for p in sources}, builds={k: sha(v) for k, v in libs.items()}
        )

    start = binding()
    require(
        start["builds"] == json.loads(Path("reports/pubchem.json").read_text())["java"]["builds"],
        "versions",
    )
    require(
        meta["source"] == SOURCE
        and meta["selector"] == start["inputs"]["grant_alkenes.py"]
        and meta["scanner"] == start["inputs"]["grant_stereo.py"],
        "selection",
    )

    def verify():
        require(binding() == start, "bindings")
        for folder in (data, root / "repeat"):
            require(json.loads((folder / "manifest.json").read_text()) == meta, "repeat")
            for name, key in (("inputs.tsv", "inputs"), ("expected.jsonl", "expectations")):
                require(sha(folder / name) == meta[key], "input binding")

    verify()
    out.mkdir(parents=True)
    grant_geometry.check(data, out / "independent.json")
    subprocess.run(
        ["javac", "-proc:none", "-cp", libs["pin"], "-d", out, probe], check=True, timeout=60
    )

    def run(name):
        cp = os.pathsep.join(map(str, (out, libs[name])))
        hashes = []
        for flag in ("-ea", "-da"):
            file = out / (name + flag + ".tsv")
            with (data / "inputs.tsv").open("rb") as s, file.open("xb") as obs, (
                out / (name + flag + ".err")
            ).open("xb") as err:
                subprocess.run(
                    [
                        "java",
                        flag,
                        "-XX:ActiveProcessorCount=2",
                        "-Xmx512m",
                        "-cp",
                        cp,
                        "GrantAlkenes",
                    ],
                    stdin=s,
                    stdout=obs,
                    stderr=err,
                    timeout=600,
                    check=True,
                )
            hashes.append(sha(file))
        require(hashes[0] == hashes[1], "assertions")
        result = alkene_compare.compare(data, file, out / (name + "-diff.tsv"))
        require(result["trace"] == hashes[0], "capture changed")
        return result

    with ThreadPoolExecutor(3) as pool:
        outcomes = dict(zip(libs, pool.map(run, libs), strict=True))
    verify()
    report = dict(
        **start,
        selection=meta,
        rdkit=json.loads((out / "independent.json").read_text()),
        outcomes=outcomes,
    )
    (out / "summary.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    require(meta["counts"]["selected"] == 3069 and sum(meta["types"].values()) == 3421, "panel")
    for name, result in outcomes.items():
        require(
            result["counts"] == {"E": 21036, "Z": 6332}
            and not (out / (name + "-diff.tsv")).stat().st_size,
            "geometry " + name,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "out", "pin", "master", "combined"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    capture(opt.root, opt.out, {k: getattr(opt, k) for k in ("pin", "master", "combined")})
