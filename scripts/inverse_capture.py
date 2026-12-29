"""Controlled COD row omission. Never writes into the upstream or build directories."""

from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from common import Path, jar, local, require, run, sha, write, read
import handed_capture as h

WRAPPER = Path("validation/ensembles/OmittedInverse.java")
INDEX = 4267
KEY = b"gJPHADILuTbGQbgI[kAHP<"
FILES = ("ID", "Angle", "Range", "Frequency", "Bins")


def transform(data):
    rows = {k: data[k].splitlines(keepends=True) for k in FILES}
    require(all(len(x) == 7382 for x in rows.values()), "unmatched resources")
    ids = [x.rstrip(b"\r\n") for x in rows["ID"]]
    require(
        len(set(ids)) == len(ids)
        and ids[INDEX] == KEY
        and ids[INDEX + 1] == KEY[:-1] + b">",
        "unexpected inverse",
    )
    result = {"bondLengthData.txt": data["lengths"]}
    for key, lines in rows.items():
        result["torsion" + key + ".txt"] = b"".join(lines[:INDEX] + lines[INDEX + 1 :])
    return result


def resources():
    with ZipFile(jar) as z:
        data = {k: z.read("resources/cod/torsion" + k + ".txt") for k in FILES}
        data["lengths"] = z.read("resources/cod/bondLengthData.txt")
    return transform(data)


def binding():
    receipt = read(local / "handed-inputs.json")
    require(
        receipt == dict(**h.binding(), capture=sha(local / "handed-1.txt"))
        and receipt["capture"] == sha(local / "handed-2.txt"),
        "original inputs",
    )
    return dict(
        original=receipt,
        wrapper=sha(WRAPPER),
        collector=sha(__file__),
        protocol=sha("docs/inverse-design.md"),
        temporary={k: hashlib.sha256(v).hexdigest() for k, v in resources().items()},
    )


def capture():
    h.plan()
    with TemporaryDirectory() as root:
        folder = Path(root) / "cod"
        folder.mkdir()
        for name, data in resources().items():
            (folder / name).write_bytes(data)
        run("javac", "-proc:none", "-cp", jar, "-d", root, h.probe, WRAPPER, timeout=60)

        def shard(start):
            return run(
                "java",
                "-Xmx256m",
                "-cp",
                os.pathsep.join([root, str(jar)]),
                "OmittedInverse",
                folder,
                *h.cases,
                input="".join(f"{s}\n" for s in h.seeds[start : start + 512]).encode(),
                stdout=PIPE,
                timeout=900,
            ).stdout

        for attempt, workers in enumerate((3, 5), 1):
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"inverse-{attempt}.txt").open("wb") as out:
                    for chunk in pool.map(shard, range(0, h.N, 512)):
                        out.write(chunk)
            print(attempt, sha(local / f"inverse-{attempt}.txt"), flush=True)


if __name__ == "__main__":
    with (local / "inverse.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        path = local / "inverse-inputs.json"
        path.unlink(missing_ok=True)
        inputs = binding()
        capture()
        require(binding() == inputs, "changed inputs")
        digest = sha(local / "inverse-1.txt")
        require(digest == sha(local / "inverse-2.txt"), "counterfactual drift")
        write(path, dict(**inputs, capture=digest))
