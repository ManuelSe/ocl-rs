"""Paired development study of vetoed ion mappings on Linux, with explicit jars."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1] / "benchmarks"
PLAN = ROOT / "ion-mapping.json"
JAVA = ROOT / "IonBench.java"
BUILDS = {
    "parent": "3561d4f61f2a113dcd357ba117582921faa7184aea563f710b74d28fae8a3a7b",
    "repair": "d4632af1cea8265d7a6f02c0bae4b26eaf9db6c9dc7460fd6c490566f134e605",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def manifest():
    return {p.name: digest(p) for p in (PLAN, JAVA, Path(__file__))}


def runs(plan):
    sizes = list(zip(plan["sizes"], plan["batch"], strict=True))
    for fork in range(plan["forks"]):
        for workers in plan["workers"]:
            for name in list(BUILDS)[::-1] if fork % 2 else BUILDS:
                jobs = [
                    (n, p, b)
                    for n, b in (sizes[::-1] if fork >= 2 else sizes)
                    for p in plan["patterns"]
                ]
                yield f"{fork}-{workers}-{name}", workers, name, jobs


def measure(parent, repair, folder):
    plan = json.loads(PLAN.read_bytes())
    jars = dict(parent=parent, repair=repair)
    require({k: digest(v) for k, v in jars.items()} == BUILDS, "jar identity")
    source = manifest()
    folder.mkdir(parents=True)
    meta = dict(
        source=source,
        builds=BUILDS,
        platform=platform.platform(),
        cpus=sorted(os.sched_getaffinity(0)),
        java=subprocess.check_output(["java", "-version"], stderr=subprocess.STDOUT, text=True),
        cpu=next(
            line.split(":", 1)[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        ),
        files={},
    )
    require(len(meta["cpus"]) >= 2, "two CPUs required")
    with TemporaryDirectory() as tmp:
        subprocess.run(
            ["javac", "-proc:none", "-cp", str(parent), "-d", tmp, str(JAVA)], check=True
        )
        for tag, w, name, jobs in runs(plan):
            data = folder / (tag + ".csv")
            rss = folder / (tag + ".rss")
            cmd = [
                "/usr/bin/time",
                "-f",
                "%M",
                "-o",
                rss,
                "java",
                *plan["jvm"],
                "-cp",
                tmp + os.pathsep + str(jars[name]),
                "IonBench",
                str(name == "repair").lower(),
                str(w),
                str(plan["warmups"]),
                str(plan["samples"]),
                *(f"{n},{p},{b}" for n, p, b in jobs),
            ]
            with data.open("x") as out:
                subprocess.run(cmd, stdout=out, timeout=180, check=True)
            for file in (data, rss):
                meta["files"][file.name] = digest(file)
            print(tag, flush=True)
    require(
        manifest() == source and {k: digest(v) for k, v in jars.items()} == BUILDS, "changed inputs"
    )
    (folder / "meta.json").write_text(json.dumps(meta, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("parent", "repair", "folder"):
        cli.add_argument(key, type=Path)
    measure(**vars(cli.parse_args()))
