"""Paired sampling of four rotors in three chain traversals."""

from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import math
import json
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

import halogen_capture
import handed_capture
import powered
import return_depth
import three_rotors
import transitions
import two_rotors
from common import Path, jar, local, require, run, sha, write

ROOT = Path(__file__).resolve().parents[1]
PROBE = ROOT / "validation/ensembles/FourRotorProbe.java"
PROTOCOL = ROOT / "docs/four-rotor-protocol.md"
N = 16384
EFFECTS = 42312
MARGIN = 0.09
RADIUS = math.sqrt(2 * math.log(2 * EFFECTS / 0.01) / N)
CASES = ("CCCCCCCl", "ClCCCCCC", "C(CCCCl)CC")


def sequence(label):
    return [
        int.from_bytes(hashlib.sha256(f"{label}/{i}".encode()).digest()[:6], "big")
        for i in range(N)
    ]


SEEDS = sequence("ocl-four-rotors-v1")


def plan():
    blocks = set(SEEDS)
    require(len(blocks) == N and not blocks.intersection({0, 1}), "invalid schedule")
    for prior in (
        [1],
        halogen_capture.SEEDS,
        powered.seeds,
        transitions.seeds,
        two_rotors.seeds,
        three_rotors.SEEDS,
        return_depth.SEEDS,
        handed_capture.seeds,
        sequence("ocl-sequence-v1"),
        sequence("ocl-inverse-paths-v1"),
    ):
        require(blocks.isdisjoint(prior), "reused seed")
    risk = 2 * EFFECTS * math.exp(-N * (MARGIN - RADIUS) ** 2 / 2)
    require(RADIUS < MARGIN and risk < 0.01, "insufficient power")
    return 1 - risk


def binding():
    return dict(
        build=powered.binding(),
        protocol=sha(PROTOCOL),
        probe=sha(PROBE),
        collector=sha(__file__),
        previous=sha(halogen_capture.__file__),
    )


def capture():
    plan()
    inputs = binding()
    with TemporaryDirectory() as build:
        library = Path(build) / "reference.jar"
        library.write_bytes(jar.read_bytes())
        require(sha(library) == inputs["build"]["jar"], "changed jar")
        run("javac", "-proc:none", "-cp", library, "-d", build, PROBE, timeout=60)

        # Completed chunks survive interruption, with independent namespaces
        # for the two schedules and for every version of the inputs.
        binding_id = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
        cache = local / "four-rotor-shards" / binding_id
        cache.mkdir(parents=True, exist_ok=True)

        def shard(start):
            target = cache / f"{attempt}-{workers}-{start}.raw"
            receipt = target.with_suffix(".sha256")
            if target.exists() and receipt.exists():
                data = target.read_bytes()
                require(hashlib.sha256(data).hexdigest() == receipt.read_text(), "damaged shard")
                return data
            data = run(
                "java",
                "-ea",
                "-Xmx256m",
                "-XX:ActiveProcessorCount=2",
                "-cp",
                os.pathsep.join([build, str(library)]),
                "FourRotorProbe",
                *CASES,
                input="".join(f"{s}\n" for s in SEEDS[start : start + 64]).encode(),
                stdout=PIPE,
                timeout=2400,
            ).stdout
            require(data.count(b"\n") == 64 * len(CASES) * 164, "incomplete shard")
            target.with_suffix(".tmp").write_bytes(data)
            target.with_suffix(".tmp").replace(target)
            receipt.with_suffix(".digest").write_text(hashlib.sha256(data).hexdigest())
            receipt.with_suffix(".digest").replace(receipt)
            return data

        digests = []
        for attempt, workers in enumerate((4, 6), 1):
            digest = hashlib.sha256()
            with ThreadPoolExecutor(max_workers=workers) as pool:
                with (local / f"four-rotors-{attempt}.txt").open("wb") as out:
                    for chunk in pool.map(shard, range(0, N, 64)):
                        out.write(chunk)
                        digest.update(chunk)
            digests.append(digest.hexdigest())
            print(attempt, digests[-1], flush=True)
    require(digests[0] == digests[1], "capture mismatch")
    require(binding() == inputs, "changed inputs")
    write(local / "four-rotor-capture.json", dict(**inputs, capture=digests[0]))


if __name__ == "__main__":
    with (local / "four-rotors.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        (local / "four-rotor-capture.json").unlink(missing_ok=True)
        capture()
