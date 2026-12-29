"""Paired sector changes for the two existing three-rotor captures."""

import itertools
import math
from collections import Counter
from subprocess import PIPE
from tempfile import TemporaryDirectory

import three_rotors as protocol
from common import Path, local, lock, read, require, run, sha, write

AUDIT = Path("validation/ensembles/RotorPathAudit.java")
ANGLES = AUDIT.with_name("ThreeRotorAudit.java")
SOURCE = Path("reports/three-rotors.json")
N = 12288
CELLS = 540
MARGIN = 0.09
RADIUS = math.sqrt(2 * math.log(2 * CELLS / 0.01) / N)


def power():
    risk = 2 * CELLS * math.exp(-N * (MARGIN - RADIUS) ** 2 / 2)
    require(RADIUS < MARGIN and risk < 0.01, "underpowered design")
    return 1 - risk


def changes(states):
    require(len(states) == 28 and states[0] != 27 and states[-1] == 27, "bad endpoints")
    require(all(type(x) is int and 0 <= x <= 27 for x in states), "bad sector")
    for left, right in itertools.pairwise(states):
        if left == 27:
            require(right == 27, "pose after exhaustion")
            yield 9
        elif right == 27:
            yield 8
        else:
            yield sum(
                bit
                for bit, divisor in ((4, 9), (2, 3), (1, 1))
                if left // divisor % 3 != right // divisor % 3
            )


def trajectories(lines, replay):
    require(len(replay) == N * 112, "audit length")
    offset = 0
    for seed in protocol.SEEDS:
        for mode in protocol.MODES:
            for name in protocol.cases:
                path = protocol.stream(lines, seed, mode, name)
                states = [state for state, tie in path if not tie]
                require(len(states) == 28, "ambiguous boundary")
                require(
                    bytes(states) == replay[offset : offset + 28],
                    "orientation mismatch",
                )
                offset += 28
                yield mode, name, states
    require(offset == len(replay) and next(lines, None) is None, "extra slots")


def summarize(rows):
    counts = Counter()
    for mode, name, states in rows:
        for slot, category in enumerate(changes(states), 2):
            counts[mode, name, slot, category] += 1
    cells = []
    for mode in protocol.MODES:
        for slot in range(2, 29):
            for category in range(10):
                x, y = (counts[mode, name, slot, category] for name in protocol.cases)
                delta = (x - y) / N
                cells.append(
                    {
                        "mode": mode,
                        "slot": slot,
                        "category": category,
                        "counts": [x, y],
                        "effect": delta,
                        "inside": abs(delta) + RADIUS < MARGIN,
                    }
                )
            for side in (0, 1):
                require(sum(c["counts"][side] for c in cells[-10:]) == N, "slot size")
    require(len(cells) == CELLS, "family size")
    return {
        "blocks": N,
        "paths": N * 4,
        "pairs": N * 108,
        "radius": RADIUS,
        "margin": MARGIN,
        "powerAtZero": power(),
        "comparisons": cells,
        "equivalent": all(c["inside"] for c in cells),
    }


def binding():
    info = read(SOURCE)
    require(info["pin"] == lock["sha"] and info["blocks"] == N, "source pin or size")
    require(info["comparator"] == sha(protocol.__file__), "capture reader changed")
    require(
        info["rotors"] == sha(protocol.two_rotors.__file__),
        "sector calculation changed",
    )
    require(len(set(protocol.SEEDS)) == N and 0 not in protocol.SEEDS, "seed schedule")
    require(
        info["raw"]
        == sha(local / "three-rotors-1.txt")
        == sha(local / "three-rotors-2.txt"),
        "capture changed",
    )
    return {
        "source": sha(SOURCE),
        "raw": info["raw"],
        "pin": info["pin"],
        "jar": info["jar"],
        "script": sha(__file__),
        "audit": sha(AUDIT),
        "angles": sha(ANGLES),
    }


def main():
    target = local / "rotor-transitions.json"
    target.unlink(missing_ok=True)
    power()
    before = binding()
    with (
        TemporaryDirectory() as classes,
        (local / "three-rotors-2.txt").open("rb") as data,
    ):
        run("javac", "-proc:none", "-d", classes, AUDIT, ANGLES, timeout=60)
        replay = run(
            "java",
            "-Xmx256m",
            "-cp",
            classes,
            "RotorPathAudit",
            stdin=data,
            stdout=PIPE,
            timeout=180,
        ).stdout
    with (local / "three-rotors-1.txt").open() as data:
        result = summarize(trajectories(data, replay))
    require(binding() == before, "inputs changed")
    write(target, dict(**before, **result))
    print(
        result["pairs"],
        "pairs",
        max(result["comparisons"], key=lambda c: abs(c["effect"])),
    )
    require(result["equivalent"], "outside development margin, see report")


if __name__ == "__main__":
    main()
