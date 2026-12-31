"""Replay five local changes on a common parent and a separately built full tree."""

from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
import json
import os
import subprocess
import sys

BASE = "4a80692d978b4b6fa38967e702209d8f57c986aa"
REVISIONS = {
    "docking-019": "8c7cd7cab94aec1c28b33f7d4876e4375bc30ac8",
    "docking-007": "655902367bc574a11dab5b1cbae6fe811dd5c668",
    "docking-018": "460a49262cd5f56e9ae22bc649dce6494e4feddf",
    "interaction-group-006": "4ee842638511d1b5c818f50c23b5d42f14ce6668",
    "selforganizer-group-004": "d337ca52efcdff8d75360c556c923b9f8c2570f6",
}
EXTRA = {
    "expmap-001": "e45b44b111fdb1c14279eae0db09d3027e9c9983",
    "rotationderivatives-001": "6a713d7018d7d1afa7eb03381ec2126a952d5d31",
    "shape-group-004": "a210e3edf890489aff4e6580697468fe864b5aac",
    "shape-group-006": "d6848919f0d86d6e6e77e8dbd8c59d8815b67af7",
}
EXTENDED = [m + 32 * i for i in range(16) for m in (30, 31)]
CODE = Path(__file__).resolve()
PROBES = CODE.parents[1] / "validation/ensembles"


def require(test, msg):
    if not test:
        raise ValueError(msg)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def capture(repo, archive, prior, out, parent, whole, gson, stage="first"):
    def git(*args):
        return subprocess.check_output(["git", "-C", repo, *args], timeout=30)

    require(stage in ("first", "extended"), "stage")
    extra = stage == "extended"
    revisions = REVISIONS | EXTRA if extra else REVISIONS
    refs = list(revisions.values())
    paths = set()
    patches = []
    for rev in refs:
        require(git("rev-parse", rev + "^").decode().strip() == BASE, "parent")
        paths.update(git("diff", "--name-only", BASE, rev).decode().splitlines())
        patches.append(git("diff", BASE, rev))
    require(
        len(paths) == (9 if extra else 6)
        and all(p.startswith("src/main/java/") and p.endswith(".java") for p in paths),
        "patch scope",
    )
    inputs = [
        parent,
        whole,
        gson,
        archive / "3HS4.cif",
        PROBES / "ZincPose.java",
        PROBES / "ZincPreparation.java",
        CODE,
    ]
    old = json.loads((prior / "captures.json").read_text())

    def binding():
        return {
            name: digest(path)
            for name, path in zip(
                ["parent", "whole"] + [p.name for p in inputs[2:]], inputs, strict=True
            )
        }

    start = binding()
    require(
        start["parent"] == old["builds"]["parent"]
        and start["whole"] == "92918df175d36567673e9fd8f9f75e5b130b25e55c9c5ae29c35de08b7790557",
        "jars",
    )
    for src in inputs[2:-1]:
        require(start[src.name] == old["inputs"][src.name], "probe or archive")
    out.mkdir(parents=True)
    subprocess.run(
        [
            "javac",
            "-proc:none",
            "-cp",
            os.pathsep.join(map(str, [parent, gson])),
            "-d",
            out,
            *inputs[4:6],
        ],
        check=True,
        timeout=60,
    )

    def subset(mask):
        selected = [p for i, p in enumerate(patches) if mask != 32 and mask & (1 << i)]
        with TemporaryDirectory() as temp:
            work = Path(temp)
            files = {}
            if selected:
                for name in sorted(paths):
                    (work / name).parent.mkdir(parents=True, exist_ok=True)
                    (work / name).write_bytes(git("show", BASE + ":" + name))
                for patch in selected:
                    subprocess.run(
                        ["git", "apply", "-"], input=patch, cwd=work, check=True, timeout=20
                    )
                files = {p: digest(work / p) for p in sorted(paths)}
                subprocess.run(
                    [
                        "javac",
                        "-J-XX:ActiveProcessorCount=2",
                        "-proc:none",
                        "--release",
                        "8",
                        "-Xlint:-options",
                        "-encoding",
                        "UTF-8",
                        "-cp",
                        parent,
                        "-d",
                        work,
                        *[work / p for p in sorted(paths)],
                    ],
                    check=True,
                    timeout=60,
                )
            cp = os.pathsep.join(map(str, [out, work, whole if mask == 32 else parent, gson]))
            output = {}
            for steps, mode in product([0, 12], ["ea", "da"]):
                key = f"{mask}-{steps}-{mode}"
                dest = out / (key + ".jsonl")
                with (out / (key + ".log")).open("xb") as log:
                    subprocess.run(
                        [
                            "java",
                            "-" + mode,
                            "-XX:ActiveProcessorCount=2",
                            "-Xmx2g",
                            "-cp",
                            cp,
                            "ZincPreparation",
                            archive / "3HS4.cif",
                            "-1",
                            "IDOSCORE",
                            str(steps),
                            dest,
                            "detached",
                        ],
                        check=True,
                        stdout=log,
                        stderr=log,
                        timeout=180,
                    )
                output[key] = digest(dest)
            print("finished", mask, flush=True)
            return str(mask), dict(records=output, files=files)

    order = EXTENDED if extra else [0, 1, 30, 31, 32, *range(2, 30)]
    with ThreadPoolExecutor(2) as pool:
        result = dict(pool.map(subset, order))
    require(start == binding(), "changed inputs")
    (out / "captures.json").write_text(
        json.dumps(
            dict(base=BASE, revisions=revisions, inputs=start, results=result),
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


if __name__ == "__main__":
    capture(*map(Path, sys.argv[1:8]), *sys.argv[8:])
