"""Check the six hydrogen observations on each mapped participant."""

import argparse
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

from grant_h_compare import compare, require, sha


def capture(root, out, gson, libs):
    here = Path(__file__).resolve()
    data = root / "data"
    meta = json.loads((data / "meta.json").read_text())
    probe = here.parents[1] / "validation/differential/GrantHydrogens.java"
    sources = [here, probe, Path("scripts/ccd.py"), gson]
    sources.extend(
        here.with_name(f"{n}.py") for n in ("grant_hydrogens", "grant_stereo", "grant_h_compare")
    )

    def binding():
        return dict(
            inputs={p.name: sha(p) for p in sources}, builds={k: sha(v) for k, v in libs.items()}
        )

    start = binding()
    require(
        start["builds"] == json.loads(Path("reports/pubchem.json").read_text())["java"]["builds"],
        "builds",
    )
    require(
        meta["scanner"] == start["inputs"]["grant_stereo.py"]
        and meta["selector"] == start["inputs"]["grant_hydrogens.py"],
        "selector",
    )
    require(
        meta["cohort"] == "9e844c55af7b256de18cd2afa8c8c6d587954833b80de40d85dc21b2b8ba5557",
        "cohort",
    )

    def verify():
        require(binding() == start, "bindings")
        for folder in (data, root / "repeat"):
            require(json.loads((folder / "meta.json").read_text()) == meta, "manifest")
            for name, key in (("inputs.tsv", "inputs"), ("expected.jsonl", "expected")):
                require(sha(folder / name) == meta[key], "input")

    verify()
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

    def run(name):
        cp = os.pathsep.join(map(str, (out, libs[name], gson)))
        hashes = []
        for flag in ("-ea", "-da"):
            file = out / (name + flag + ".jsonl")
            with (data / "inputs.tsv").open("rb") as inp, file.open("xb") as obs, (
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
                        "GrantHydrogens",
                    ],
                    stdin=inp,
                    stdout=obs,
                    stderr=err,
                    check=True,
                    timeout=900,
                )
            hashes.append(sha(file))
        require(hashes[0] == hashes[1], "assertions")
        return hashes[0]

    with ThreadPoolExecutor(3) as pool:
        hashes = dict(zip(libs, pool.map(run, libs), strict=True))
    results = {}
    outcomes = {}
    for name, digest in hashes.items():
        if digest not in results:
            results[digest] = compare(data, out / (name + "-ea.jsonl"), out / (name + "-diff.tsv"))
        outcomes[name] = results[digest]
        for flag in ("-ea", "-da"):
            require(
                sha(out / (name + flag + ".jsonl")) == outcomes[name]["capture"] == digest, "trace"
            )
    verify()
    report = dict(**start, selection=meta, outcomes=outcomes)
    (out / "summary.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    n = meta["counts"]["mapped"]
    require(n == 1504112, "mapped count")
    for name, result in outcomes.items():
        c = result["counts"]
        for k in range(6):
            require(c.get(f"{k}/matches") == n, "hydrogen count " + name + " " + str(k))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "out", "gson", "pin", "master", "combined"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    capture(
        opt.root, opt.out, opt.gson, {k: getattr(opt, k) for k in ("pin", "master", "combined")}
    )
