"""Check ESR label exchange and whole-group inversion on finite symmetric panels."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import zip_longest
import json
from pathlib import Path
import sys


def reverse(n, word, ring):
    r = int(f"{word:0{n}b}"[::-1], 2)
    if ring:
        return ((r << 1) & ((1 << n) - 1)) | (r >> (n - 1))
    return r


def meanings(n, a, b, w, ring):
    full = (1 << n) - 1
    words = (w, w ^ a, w ^ b, w ^ a ^ b)
    axis = ring and any(
        all((v >> i ^ v >> (n - i)) & 1 for i in range(1, (n + 1) // 2)) for v in words
    )
    return axis, frozenset(min(v, full ^ reverse(n, v, ring)) for v in words)


def chain(lines):
    results = {}
    rows = iter(lines)
    for t in (1, 2):
        by_id = defaultdict(set)
        by_set = defaultdict(set)
        c = Counter()
        for w in range(256):
            fields = next(rows, "").split()
            if len(fields) != 6 or fields[:2] != [str(t), str(w)]:
                raise ValueError("chain sequence")
            _, _, key, swap, reverse_key, back = fields
            meaning = meanings(8, 11, 164, w, False)[1]
            for k in (key, swap, reverse_key, back):
                by_id[k].add(meaning)
                by_set[meaning].add(k)
            c["renumber"] += key != swap
            c["reverse"] += key != reverse_key
            c["roundTrip"] += key != back
        c["alternativeSets"] = len(by_set)
        c["ids"] = len(by_id)
        c["splits"] = sum(len(v) > 1 for v in by_set.values())
        c["joins"] = sum(len(v) > 1 for v in by_id.values())
        results[str(t)] = dict(c)
    if next(rows, None) is not None:
        raise ValueError("extra chain")
    return results


def frames():
    for n in range(3, 9):
        full = (1 << n) - 1
        for t in (1, 2):
            for a in range(1, full):
                for b in range(a + 1, full):
                    if a & b or (n > 6 and (reverse(n, a, True) != a or reverse(n, b, True) != b)):
                        continue
                    yield n, t, a, b


def read_panel(lines, groups=None):
    rows = iter(lines)
    for n, t, a, b in frames() if groups is None else groups:
        keys = []
        flags = []
        for w in range(1 << n):
            f = next(rows, "").split()
            if (
                len(f) != 7
                or tuple(map(int, f[:5])) != (n, t, a, b, w)
                or not 0 <= int(f[5]) <= 255
            ):
                raise ValueError("ring sequence")
            keys.append(f[6])
            flags.append(int(f[5]))
        for w, k in enumerate(keys):
            if flags[w] & 3 != (k != keys[w ^ a]) + 2 * (k != keys[w ^ b]):
                raise ValueError("inconsistent inversion flags")
            yield n, t, a, b, w, flags[w], k
    if next(rows, None) is not None:
        raise ValueError("extra ring")


def rings(lines, groups=None):
    totals = defaultdict(Counter)
    first_id = {}
    first_set = {}
    for n, t, a, b, w, flags, key in read_panel(lines, groups):
        axis, meaning = meanings(n, a, b, w, True)
        first = first_id.setdefault((n, t, key), meaning)
        prior = first_set.setdefault((n, t, meaning), key)
        if (flags & 192) != 64 * (first != meaning) + 128 * (prior != key):
            raise ValueError("inconsistent relation flags")
        c = totals["axis" if axis else "ordinary"]
        c["rows"] += 1
        c["transformationFailures"] += bool(flags & 31)
        for i, k in enumerate(
            (
                "flipA",
                "flipB",
                "shuffleAndSwap",
                "reflection",
                "renumber",
                "decode",
                "sharedKey",
                "otherRepresentation",
            )
        ):
            c[k] += bool(flags & (1 << i))
    return dict(totals)


def delta(before, after):
    c = Counter()
    for old, new in zip_longest(before, after):
        if not old or not new or old[:5] != new[:5]:
            raise ValueError("unmatched rings")
        x, y = old[-2], new[-2]
        c["newlyFailedChecks"] += (y & ~x & 127).bit_count()
        c["repairedRows"] += bool(x & 31) and not y & 31
        c["changedKeys"] += old[-1] != new[-1]
        c["changedPassingKeys"] += not x & 31 and old[-1] != new[-1]
    return dict(c)


def capture(folder, version):
    result = {}
    for kind, reader in (("CrossLabels", chain), ("DoubleRing", rings)):
        p = folder / f"{version}-{kind}.txt"
        with p.open() as lines:
            result[kind] = {"sha256": sha256(p.read_bytes()).hexdigest(), "counts": reader(lines)}
    return result


def audit(folder):
    versions = (
        "pin",
        "master",
        "pr357",
        "pool12",
        "canonical-014",
        "canonical-015",
        "pool",
        "plus",
        "union91",
        "union93",
    )
    report = {v: capture(folder, v) for v in versions}
    for old, new in (
        ("pr357", "canonical-014"),
        ("pr357", "canonical-015"),
        ("pool12", "pool"),
        ("pr357", "pool"),
        ("pool", "plus"),
        ("union91", "union93"),
    ):
        with (folder / f"{old}-DoubleRing.txt").open() as l, (
            folder / f"{new}-DoubleRing.txt"
        ).open() as r:
            report[new]["from_" + old] = delta(read_panel(l), read_panel(r))
    return report


if __name__ == "__main__":
    report = audit(Path(sys.argv[1]))
    print(json.dumps(report, sort_keys=True, indent=2))
    raise SystemExit(
        2
        if any(
            c["transformationFailures"]
            for row in report.values()
            for c in row["DoubleRing"]["counts"].values()
        )
        else 0
    )
