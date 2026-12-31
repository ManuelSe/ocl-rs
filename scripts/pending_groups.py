"""Audit pairs of chain and ring captures, including unresolved stereo flags."""

from collections import Counter, defaultdict
from pathlib import Path
from itertools import zip_longest
import hashlib, json, sys


def reflect(n, w, ring):
    rev = int(format(w, f"0{n}b")[::-1], 2)
    if ring:
        rev = ((rev << 1) & ((1 << n) - 1)) | (rev >> (n - 1))
    return rev


def classify(n, w, pos, ring):
    full = (1 << n) - 1
    b = 1 << (pos % n) if pos >= 0 else 0
    a = full ^ b if pos != -2 else 0
    words = {w, w ^ a, w ^ b, w ^ a ^ b}
    kind = ["absolute", "group"][pos + 2] if pos < 0 else ("unknown" if pos < n else "singleton")
    if ring and any(
        all((x >> i ^ x >> (n - i)) & 1 for i in range(1, (n + 1) // 2)) for x in words
    ):
        kind = "axis"
    identity = min(
        pair for x in words for pair in ((b, x), (reflect(n, b, ring), full ^ reflect(n, x, ring)))
    )
    meaning = frozenset(min(x, full ^ reflect(n, x, ring)) for x in words)
    return kind, identity, meaning


def frames(ring):
    for n in range(3, 9) if ring else (5, 7, 9):
        full = (1 << n) - 1
        for t in (1, 2):
            for w in range(full + 1):
                for pos in range(-2, 2 * n):
                    if 0 <= pos < n and w >> pos & 1:
                        continue
                    if not ring:
                        b = 0 if pos < 0 else 1 << (pos % n)
                        if any(
                            (x ^ full ^ reflect(n, x, False)) == 1 << (n // 2) for x in (w, w ^ b)
                        ):
                            continue
                    yield n, t, w, pos


def audit(before, after, ring):
    counts = defaultdict(Counter)
    groups = defaultdict(set)
    seen = defaultdict(set)
    for coord, left, right in zip_longest(frames(ring), before, after):
        if None in (coord, left, right):
            raise ValueError("incomplete capture")
        n, t, w, pos = coord
        kind, identity, meaning = classify(n, w, pos, ring)
        table = counts[kind]
        table["rows"] += 1
        for label, row in [("before", left), ("after", right)]:
            *where, flags, key = row.split()
            if tuple(map(int, where)) != coord or not 0 <= int(flags) < 128:
                raise ValueError("invalid frame")
            groups[label, kind, n, t, identity].add(key)
            seen[label, kind, n, t, key].add(meaning)
            if label == "before":
                old, prior = int(flags), key
            else:
                current = int(flags)
                if key != prior:
                    table["changed"] += 1
                if old and not current:
                    table["fixed"] += 1
                if current & ~old:
                    table["newFailures"] += 1
                if current:
                    table[f"remaining-{current}"] += 1
                if not old and key != prior:
                    table["changedPassing"] += 1
    for metric, grouping in [("splits", groups), ("joins", seen)]:
        for (label, kind, *_), values in grouping.items():
            if len(values) > 1:
                counts[kind][f"{metric}-{label}"] += 1
    return dict(counts)


def main(folder):
    result = {}
    outstanding = False
    for parent, child in [("pr357", "pool"), ("union88", "union89")]:
        for panel in ("Probe", "Ring"):
            a, b = [(folder / f"{key}-{panel}.tsv").read_bytes() for key in (parent, child)]
            table = audit(a.decode().splitlines(), b.decode().splitlines(), panel == "Ring")
            result[child + "-" + panel] = dict(
                before=hashlib.sha256(a).hexdigest(),
                after=hashlib.sha256(b).hexdigest(),
                counts=table,
            )
            outstanding |= any(
                metric.startswith(
                    ("remaining-", "joins-after", "splits-after", "newFailures", "changedPassing")
                )
                for v in table.values()
                for metric in v
            )
    print(json.dumps(result, indent=2, sort_keys=True))
    return 2 if outstanding else 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1])))
