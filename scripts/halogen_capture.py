"""Paired mirror and traversal sequences on synthetic fluoro- and bromobutane."""

from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import math
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

import handed_capture
import powered
import return_depth
import three_rotors
import transitions
import two_rotors
from common import Path, jar, local, require, run, sha, write

ROOT = Path(__file__).resolve().parents[1]
PROBE = ROOT / "validation/ensembles/HalogenPaths.java"
PROTOCOL = ROOT / "docs/halogen-protocol.md"
N = 12288
EFFECTS = 4352
MARGIN = 0.10
RADIUS = math.sqrt(2 * math.log(2 * EFFECTS / 0.01) / N)
CASES = tuple(name.replace("Cl", halogen) for halogen in ("F", "Br") for name in handed_capture.cases)


def sequence(label):
    return [int.from_bytes(hashlib.sha256(f"{label}/{i}".encode()).digest()[:6], "big") for i in range(N)]


SEEDS = sequence("ocl-halogen-paths-v1")


def plan():
    blocks = set(SEEDS)
    require(len(blocks) == N and not blocks.intersection({0, 1}), "invalid schedule")
    for prior in (powered.seeds, transitions.seeds, two_rotors.seeds, three_rotors.SEEDS,
                  return_depth.SEEDS, handed_capture.seeds, sequence("ocl-sequence-v1")):
        require(blocks.isdisjoint(prior), "reused seed")
    risk = 2 * EFFECTS * math.exp(-N * (MARGIN - RADIUS) ** 2 / 2)
    require(RADIUS < MARGIN and risk < 0.01, "insufficient power")
    return 1 - risk


def binding():
    return dict(build=powered.binding(), protocol=sha(PROTOCOL), probe=sha(PROBE),
                collector=sha(__file__), previous=sha(handed_capture.__file__))


def capture():
    plan()
    inputs = binding()
    with TemporaryDirectory() as build:
        library = Path(build) / "reference.jar"
        library.write_bytes(jar.read_bytes())
        require(sha(library) == inputs["build"]["jar"], "changed jar")
        run("javac", "-proc:none", "-cp", library, "-d", build, PROBE, timeout=60)

        def shard(start):
            return run(
                "java", "-ea", "-Xmx256m", "-XX:ActiveProcessorCount=2",
                "-cp", os.pathsep.join([build, str(library)]), "HalogenPaths", *CASES,
                input="".join(f"{s}\n" for s in SEEDS[start:start + 256]).encode(),
                stdout=PIPE, timeout=2400,
            ).stdout

        digests = []
        for attempt, workers in enumerate((6, 5), 1):
            digest = hashlib.sha256()
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"halogen-{attempt}.txt").open("wb") as out:
                    for chunk in pool.map(shard, range(0, N, 256)):
                        out.write(chunk)
                        digest.update(chunk)
            digests.append(digest.hexdigest())
            print(attempt, digests[-1], flush=True)
    require(digests[0] == digests[1], "capture mismatch")
    require(binding() == inputs, "changed inputs")
    write(local / "halogen-capture.json", dict(**inputs, capture=digests[0]))


if __name__ == "__main__":
    with (local / "halogen.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        (local / "halogen-capture.json").unlink(missing_ok=True)
        capture()
