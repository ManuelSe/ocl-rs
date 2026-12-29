"""Compare state sets and paths on both existing three-rotor captures."""

from collections import Counter, defaultdict
import json
from subprocess import PIPE
from tempfile import TemporaryDirectory
import math

import three_rotors as study
from common import Path, local, read, require, run, sha, write

CAPTURE = "59ae989713db6f904a748852fcb3890086e565350df99d1538684a8c44754b55"


def poses(lines, seed, mode, name):
    rows = [next(lines, "") for _ in range(study.SLOTS)]
    states = study.stream(iter(rows), seed, mode, name)
    result = []
    for row, (state, tie) in zip(rows, states, strict=True):
        require(tie == 0, "sector boundary")
        if state == study.EXHAUSTED:
            break
        fields = row.split()
        first = list(map(float, fields[5:8]))
        last = list(map(float, fields[25:28]))
        distance = math.dist(first, last)
        require(math.isfinite(distance), "endpoints")
        result.append((state, distance))
    return result


def path(rows):
    labels = []
    lengths = defaultdict(list)
    for label, distance in rows:
        labels.append(label)
        lengths[label].append(distance)
    transitions = Counter(zip(labels, labels[1:] + [study.EXHAUSTED], strict=True))
    return labels, lengths, transitions


def compare(left, right):
    a, u, x = path(left)
    b, v, y = path(right)
    prefix = 0
    for i, j in zip(a, b):
        if i != j:
            break
        prefix += 1
    counts = Counter(
        pairs=1, sequenceChanged=int(a != b), lengthChanged=int(len(a) != len(b)),
        setChanged=int(u.keys() != v.keys()), countsChanged=int(Counter(a) != Counter(b)),
        edgesChanged=int(x != y), poses=len(a) + len(b),
        repeats=int(len(a) != len(u)) + int(len(b) != len(v)),
        sameSlot=sum(i == j for i, j in zip(a, b)),
        bothSlots=min(len(a), len(b)), oneSlot=abs(len(a)-len(b)),
    )
    differences = [abs(p - q) for key in u.keys() & v.keys() for p, q in zip(u[key], v[key])]
    counts.update(matched=len(differences), unmatched=len(a) + len(b) - 2 * len(differences),
                  above005=sum(d > .05 for d in differences), above010=sum(d > .10 for d in differences))
    return counts, prefix, max(differences, default=0.)


def summarize(lines, reverse=False):
    total = {mode: Counter() for mode in study.MODES}
    prefixes = {mode: Counter() for mode in study.MODES}
    maximum = dict.fromkeys(study.MODES, 0.)
    large = {mode: {} for mode in study.MODES}
    for seed in study.SEEDS:
        for mode in study.MODES:
            a, b = (poses(lines, seed, mode, name) for name in study.cases)
            counts, prefix, peak = compare(b, a) if reverse else compare(a, b)
            # Retain the canonical input order for the between-strategy check.
            other = dict(b)
            for state, span in a:
                if state in other and abs(span - other[state]) > .05:
                    large[mode][seed, state] = (span, other[state])
            total[mode].update(counts)
            prefixes[mode][prefix] += 1
            maximum[mode] = max(maximum[mode], peak)
    require(next(lines, None) is None, "trailing frames")
    for mode, counts in total.items():
        require(counts["pairs"] == study.N == sum(prefixes[mode].values()), "seed count")
        require(counts["poses"] == 2 * counts["matched"] + counts["unmatched"], "pose accounting")
        require(counts["poses"] == 2 * counts["bothSlots"] + counts["oneSlot"], "slot accounting")
    pure, adaptive = large.values()
    require(pure == adaptive, "different large differences")
    require(all(len(pure) == c["above005"] for c in total.values()), "large count")
    return dict(totals=total, prefix=prefixes, maximum=maximum,
                largeSeeds=len({seed for seed, _ in pure}),
                largeBySector=Counter(state for _, state in pure))


AUDIT = Path("validation/ensembles/ThreeRotorAudit.java")
PROBE = Path("validation/ensembles/ThreeRotorPaths.java")


def check_independent(report, rows):
    """With no repeats, each path is fully determined by its directed edges and stop."""
    keys = ("setChanged", "lengthChanged", "matched", "unmatched", "sameSlot",
            "bothSlots", "oneSlot", "above005", "above010")
    require(len(rows) == 5, "incomplete recount")
    for index, mode in enumerate(study.MODES):
        counts = report["totals"][mode]
        fields = rows[2 * index].split()
        require(len(fields) == len(keys) + 1, "count fields")
        for name, value in zip(keys, fields[:-1], strict=True):
            require(int(value) == counts[name], "changed " + name)
        require(abs(float(fields[-1]) - report["maximum"][mode]) <= 1e-12, "maximum")
        hist = json.loads(rows[2 * index + 1])
        require(hist == [report["prefix"][mode].get(i, 0) for i in range(28)], "prefix")
        require(sum(hist) == study.N == counts["pairs"], "pairs")
        require(counts["poses"] == counts["matched"] * 2 + counts["unmatched"], "poses")
        require(counts["repeats"] == 0 and counts["setChanged"] == counts["countsChanged"],
                "sector visits")
        require(counts["sequenceChanged"] == study.N == counts["edgesChanged"], "order")

    histogram = json.loads(rows[-1])
    require(histogram == [report["largeSeeds"]] +
            [report["largeBySector"].get(i, 0) for i in range(27)], "large differences")


def independent(file):
    with TemporaryDirectory() as work:
        seeds = Path(work) / "seeds"
        seeds.write_text("".join(f"{seed}\n" for seed in study.SEEDS))
        run("javac", "-proc:none", "-d", work, AUDIT, PROBE, timeout=60)
        with file.open("rb") as data:
            result = run("java", "-Xmx256m", "-cp", work, "ThreeRotorPaths", seeds,
                         stdin=data, stdout=PIPE, timeout=240)
        return result.stdout.decode("ascii").splitlines()


def bindings():
    return dict(study=study.binding(), probe=sha(PROBE), normals=sha(AUDIT), script=sha(__file__))


def main():
    output = local / "three-paths.json"
    output.unlink(missing_ok=True)
    study.plan()
    before = bindings()
    report = read(local / "three-rotors.json")
    require(all(report[k] == v for k, v in before["study"].items()), "study binding")
    reports = []
    for n in (1, 2):
        file = local / f"three-rotors-{n}.txt"
        require(sha(file) == report["raw"] == CAPTURE, "unexpected input")
        with file.open() as stream:
            reports.append(summarize(stream, reverse=n == 2))
        require(sha(file) == CAPTURE, "changed input")
    require(reports[0] == reports[1], "capture or reversal disagreement")
    check_independent(reports[0], independent(file))
    require(sha(file) == CAPTURE and before == bindings(), "changed recount inputs")
    write(output, dict(raw=CAPTURE, binding=before, **reports[0]))
    print(reports[0]["totals"])


if __name__ == "__main__":
    main()
