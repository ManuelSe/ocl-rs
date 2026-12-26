"""Paired transition equivalence for three conformer calls per traversal."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import math
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

import powered
from common import Path, jar, local, require, run, sha, write

probe = Path("validation/ensembles/TransitionProbe.java")
N = 8192
MARGIN = 0.10
COMPARISONS = 56
RADIUS = 2 * math.sqrt(math.log(2 * COMPARISONS / 0.01) / (2 * N))
seeds = [
    int.from_bytes(hashlib.sha256(f"ocl-transitions-v1/{i}".encode()).digest()[:6], "big")
    for i in range(N)
]


def plan():
    require(len(set(seeds)) == N and 0 not in seeds, "invalid seed")
    require(set(seeds).isdisjoint(powered.seeds), "reused seed")
    slack = (MARGIN - RADIUS) / 2
    risk = 2 * COMPARISONS * math.exp(-2 * N * slack**2)
    require(slack > 0 and risk < 0.01, "insufficient power")
    return 1 - risk


def capture(build):
    run("javac", "-proc:none", "-cp", jar, "-d", build, probe, timeout=60)

    def shard(start):
        return run(
            "java", "-Xmx256m", "-cp", os.pathsep.join([str(build), str(jar)]),
            "TransitionProbe", *powered.cases,
            input="".join(f"{s}\n" for s in seeds[start:start + 512]).encode(),
            stdout=PIPE, timeout=600,
        ).stdout

    for attempt, workers in enumerate((4, 6), 1):
        with ThreadPoolExecutor(max_workers=workers) as pool:
            with (local / f"transitions-{attempt}.txt").open("wb") as stream:
                for chunk in pool.map(shard, range(0, N, 512)):
                    stream.write(chunk)


def stream(lines, seed, name):
    frames = []
    for slot in (1, 2, 3):
        index, _, data = next(lines, "").strip().partition(" ")
        require(index == str(slot), "slot or order")
        if data == f"{seed} {name} exhausted":
            require(slot > 1, "no first conformer")
            frames.append(3)
        else:
            require(3 not in frames, "frame after exhaustion")
            frames.append(powered.classify(data, seed, name))
    return tuple(frames)


def block_rows(lines):
    for seed in seeds:
        yield tuple(stream(lines, seed, name) for name in powered.cases)
    require(next(lines, None) is None, "trailing frames")


def compare(rows):
    require(len(rows) == N, "incomplete blocks")
    names = list(powered.cases)
    results = []
    for slot in range(2):
        counts = [
            Counter(pair[slot:slot + 2] for pair in column)
            for column in zip(*rows, strict=True)
        ]
        for i in (0, 2):
            for first in range(3 + slot):
                for second in range(4):
                    key = first, second
                    a, b = counts[i][key], counts[i + 1][key]
                    effect = (a - b) / N
                    require(
                        abs(effect) + RADIUS < MARGIN,
                        f"transition {names[i]} slot {slot+1} {key} drift {effect}",
                    )
                    results.append(dict(
                        traversal=names[i:i + 2], slot=slot + 1, pair=key,
                        counts=[a, b], effect=effect,
                    ))
    require(len(results) == COMPARISONS, "missing comparisons")
    return results


def controls(lines):
    rejected = 0

    def reject(fn, *args):
        nonlocal rejected
        try:
            fn(*args)
        except ValueError:
            rejected += 1
            return
        raise ValueError("accepted damaged transition evidence")

    first, second, third = lines[:3]
    name = next(iter(powered.cases))
    seed = seeds[0]
    damaged = first.split()
    damaged[-1] = "0"  # sever the terminal C-C bond
    exhausted = [first, f"2 {seed} {name} exhausted", f"3 {seed} {name} exhausted"]
    require(stream(iter(exhausted), seed, name)[1:] == (3, 3), "valid termination")
    for bad in (
        [first, third, second],
        [first, second],
        [first.replace(str(seed), "0"), second, third],
        [first.replace(name, "ClCCC"), second, third],
        [" ".join(damaged), second, third],
        [f"1 {seed} {name} exhausted", second, third],
        [first, f"2 {seed} {name} exhausted", "3" + first[1:]],
    ):
        reject(stream, iter(bad), seed, name)
    reject(list, block_rows(iter([*lines, first])))
    # Same per-slot marginals, perfectly correlated vs alternating basins.
    flat, inverse = (0, 0, 0), (1, 1, 1)
    good = [(flat,) * 4, (inverse,) * 4] * (N // 2)
    compare(good)
    reject(compare, good[:-1])
    for i in (1, 3):
        for j in (0, 2):
            bad = []
            for pair in (flat, inverse):
                row = [pair] * 4
                altered = list(pair)
                altered[j] = 1 - altered[j]
                row[i] = tuple(altered)
                bad.append(tuple(row))
            reject(compare, bad * (N // 2))
    original = (flat,) * 4
    altered = (flat, inverse, flat, flat)
    compare([altered] * 428 + [original] * (N - 428))
    reject(compare, [altered] * 429 + [original] * (N - 429))
    return rejected


def inspect():
    first = local / "transitions-1.txt"
    require(sha(first) == sha(local / "transitions-2.txt"), "capture drift")
    lines = first.read_text().splitlines()
    rows = list(block_rows(iter(lines)))
    results = compare(rows)
    return dict(
        sequences=sequence_diagnostic(rows),
        blocks=N, slots=len(lines), raw=sha(first), comparisons=results,
        powerLowerBound=plan(), radius=RADIUS, margin=MARGIN, rejected=controls(lines),
        categories=["anti", "positive", "negative", "exhausted"],
        discordant=[
            sum(row[i] != row[i + 1] for row in rows) for i in (0, 2)
        ],
    )


def sequence_diagnostic(rows):
    # Descriptive only. Do not assume that the generator must exhaust
    # permutations before returning null or that no proposals are rejected.
    summaries = {}
    for name, column in zip(powered.cases, zip(*rows, strict=True), strict=True):
        counts = Counter(column)
        summaries[name] = {
            "exhausted": sum(n for key, n in counts.items() if 3 in key),
            "permutations": sum(n for key, n in counts.items() if set(key) == {0, 1, 2}),
            "streams": {"".join(map(str, k)): n for k, n in counts.items()},
        }
    return summaries


def binding():
    source = powered.binding()
    source.update(
        probe=sha(probe),
        geometry=sha(powered.__file__),
        comparator=sha(__file__),
    )
    return source


def main():
    path = local / "transitions.json"
    path.unlink(missing_ok=True)
    source = binding()
    plan()
    with TemporaryDirectory() as tmp:
        capture(tmp)
    report = inspect()
    require(source == binding(), "changed inputs during transition study")
    write(path, dict(**source, **report))
    print(report["slots"], "slots,", len(report["comparisons"]), "effects")
    print(report["discordant"], "discordant streams,", report["rejected"], "controls rejected")


if __name__ == "__main__":
    with (local / "transitions.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
