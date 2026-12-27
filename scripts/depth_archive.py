"""Replay per-seed state counts without generating or retaining local coordinates."""

from collections import Counter
import argparse
import re

import audit_return_depth as audit
import return_depth as protocol
from common import Path, dump, local, read, require, sha, write


def encode(lines, seeds):
    """One line per seed in strategy, molecule, traversal, slot order."""
    for seed in seeds:
        groups = audit.block(lines, seed)
        row = "".join(str(s) for _, _, pair in groups for seq in pair for s in seq)
        yield f"{seed} {row}\n"
    require(next(lines, None) is None, "extra coordinate data")


def count(lines, seeds):
    bins, discordance = Counter(), Counter()
    for seed in seeds:
        prefix = f"{seed} "
        row = next(lines, "")
        require(row.startswith(prefix), "wrong seed or order")
        data = row[len(prefix):]
        require(re.fullmatch(r"[0-9]{80}\n", data), "state row")
        for j in range(4):
            m, g = 2 + j // 2, j % 2
            start = 20 * j
            x = data[start:start + 10]
            y = data[start + 10:start + 20]
            discordance[m, g] += x != y
            for i, states in enumerate((x, y)):
                require(re.fullmatch(r"[0-8]+9*", states), "empty or resumed stream")
                for slot, value in enumerate(states, 1):
                    bins[m, g, slot, int(value), i] += 1
    require(next(lines, None) is None, "extra state row")
    return bins, discordance


def verify(directory):
    states = directory / "return-depth.txt"
    report = read(directory / "return-depth.json")
    info = read(directory / "return-depth-index.json")
    inputs = {
        "common": "scripts/common.py",
        "comparator": "scripts/return_depth.py",
        "first": "scripts/powered.py",
        "transitions": "scripts/transitions.py",
        "rotors": "scripts/two_rotors.py",
        "probe": protocol.PROBE,
    }
    expected = set(inputs) | {
        "runtime", "build", "jar", "pin", "raw", "blocks", "slots", "frames", "exhausted",
        "boundaryTies", "comparisons", "groups", "margin", "radius", "powerAtZero", "equivalent",
    }
    require(set(report) == expected, "report fields")
    for field in ("build", "jar", "raw"):
        value = report[field]
        require(isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value), field)
    require(isinstance(report["runtime"], str) and report["runtime"].strip(), "runtime")
    for field in ("blocks", "slots", "frames", "exhausted", "boundaryTies"):
        require(type(report[field]) is int, field)
    for name, path in inputs.items():
        require(report[name] == sha(path), f"changed protocol input {name}")
    require(report["pin"] == protocol.powered.lock["sha"], "changed pin")
    require(dump(info) == dump(index(directory)), "changed archive")
    protocol.plan()
    with states.open(encoding="ascii", newline="") as rows:
        audit.check(report, *count(rows, protocol.SEEDS))


def index(directory):
    return {
        "audit": sha("scripts/audit_return_depth.py"),
        "states": sha(directory / "return-depth.txt"),
        "report": sha(directory / "return-depth.json"),
    }


def export():
    report = read(local / "return-depth.json")
    raw = local / "return-depth-1.txt"
    before = protocol.binding()
    require(all(report[k] == v for k, v in before.items()), "source binding")
    require(sha(raw) == report["raw"] == sha(local / "return-depth-2.txt"), "capture drift")
    with raw.open() as lines:
        payload = "".join(encode(lines, protocol.SEEDS))
    require(sha(raw) == report["raw"] and before == protocol.binding(), "changed inputs")
    audit.check(report, *count(iter(payload.splitlines(True)), protocol.SEEDS))
    (local / "return-depth.txt").write_bytes(payload.encode("ascii"))
    write(local / "return-depth-index.json", index(local))
    verify(local)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", action="store_true", help="write local evidence only")
    if parser.parse_args().export:
        export()
    else:
        verify(Path("reports"))
    print("Verified 983,040 ordered states and 400 comparisons")
