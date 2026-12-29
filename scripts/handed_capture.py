"""Handed conformer capture, development screen."""

from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import math
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

import powered
import transitions
import two_rotors
import three_rotors
import return_depth
from common import Path, jar, local, require, run, sha, write

probe = Path("validation/ensembles/TwoRotorProbe.java")
cases = {
    "C[C@H](Cl)CC": (0, 1, 2, 3, 4),
    "CC[C@@H](Cl)C": (4, 2, 3, 1, 0),
    "C[C@@H](Cl)CC": (0, 1, 2, 3, 4),
    "CC[C@H](Cl)C": (4, 2, 3, 1, 0),
}
N, EFFECTS, MARGIN = 8192, 48, 0.1
RADIUS = math.sqrt(2 * math.log(2 * EFFECTS / 0.01) / N)
seeds = [
    int.from_bytes(
        hashlib.sha256(f"ocl-handed-v1/{i}".encode()).digest()[:6], "big"
    )
    for i in range(N)
]


def plan():
    require(len(set(seeds)) == N and not {0, 1}.intersection(seeds), "invalid schedule")
    consecutive = [
        int.from_bytes(hashlib.sha256(f"ocl-sequence-v1/{i}".encode()).digest()[:6], "big")
        for i in range(N)
    ]
    for prior in (powered.seeds, transitions.seeds, two_rotors.seeds,
                  return_depth.SEEDS, three_rotors.SEEDS, consecutive):
        require(set(seeds).isdisjoint(prior), "reused block")
    risk = 2 * EFFECTS * math.exp(-N * (MARGIN - RADIUS) ** 2 / 2)
    require(RADIUS < MARGIN and risk < 0.01, "insufficient power")
    return 1 - risk


def capture():
    plan()
    with TemporaryDirectory() as build:
        run("javac", "-proc:none", "-cp", jar, "-d", build, probe, timeout=60)

        def shard(start):
            return run(
                "java",
                "-Xmx256m",
                "-cp",
                os.pathsep.join([build, str(jar)]),
                "TwoRotorProbe",
                *cases,
                input="".join(f"{s}\n" for s in seeds[start : start + 512]).encode(),
                stdout=PIPE,
                timeout=900,
            ).stdout

        for attempt, workers in enumerate((3, 5), 1):
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"handed-{attempt}.txt").open("wb") as out:
                    for chunk in pool.map(shard, range(0, N, 512)):
                        out.write(chunk)



def binding():
    return dict(
        build=powered.binding(),
        probe=sha(probe),
        collector=sha(__file__),
        protocol=sha("docs/handed-conformers.md"),
    )


if __name__ == "__main__":
    with (local / "handed.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        path = local / "handed-inputs.json"
        path.unlink(missing_ok=True)
        inputs = binding()
        power = plan()
        print(power, RADIUS, flush=True)
        capture()
        require(inputs == binding(), "changed inputs")
        digest = sha(local / "handed-1.txt")
        require(digest == sha(local / "handed-2.txt"), "capture mismatch")
        write(path, dict(**inputs, capture=digest))
        print(digest)
