"""Compare decoded stereo sets to the independent two-component group action."""

import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path


def designs():
    for n in range(3, 9):
        for mask in range(2, 1 << n, 2):
            bits = format(mask, f"0{n}b")
            if bits == bits[::-1]:
                yield from itertools.product([n], [mask], (1, 2), range(16), range(8))


def configurations(word):
    # Generate all allowed whole-group flips in the written frame.
    values = set()
    for flip in (0, 0b1001, 0b0110, 0b1111):
        a, b, c, d = ((word ^ flip) >> i & 1 for i in range(4))
        values.add((a ^ b) + 2 * c + 4 * d)
    return sum(1 << v for v in values)


def audit(rows):
    keys = defaultdict(set)
    groups = defaultdict(set)
    drift = Counter()
    observed = Counter()
    wrong = 0
    for frame, row in itertools.zip_longest(designs(), rows):
        if frame is None or row is None:
            raise ValueError("wrong panel size")
        *coord, bits, stable, key = row.split()
        if tuple(map(int, coord)) != frame or stable not in ("true", "false"):
            raise ValueError("unexpected frame")
        n, mask, kind, word, mode = frame
        expected = configurations(word)
        if stable == "false":
            drift[f"{n}/{mask}"] += 1
        observed[bits] += 1
        wrong += int(bits) != expected
        family = (n, mask, kind)
        groups[family, expected].add(key)
        keys[key].add((family, expected))
    return dict(
        rows=sum(observed.values()),
        decoded=dict(observed),
        wrong=wrong,
        classes=len(groups),
        ids=len(keys),
        unstable=sum(drift.values()),
        byChain=dict(drift),
        joins=sum(len(v) > 1 for v in keys.values()),
        splits=sum(len(v) > 1 for v in groups.values()),
    )


def main(paths):
    result = {}
    for raw in paths:
        p = Path(raw)
        label = p.name.removesuffix("-ea.tsv")
        if label in result or label == p.name:
            raise ValueError("supply unique -ea.tsv paths")
        data = p.read_bytes()
        if data != p.with_name(label + "-da.tsv").read_bytes():
            raise ValueError("assertion mode mismatch")
        result[label] = dict(
            sha256=hashlib.sha256(data).hexdigest(), **audit(data.decode().splitlines())
        )
    if not result:
        raise ValueError("missing observations")
    print(json.dumps(result, indent=2, sort_keys=True))
    return (
        2
        if any(x[k] for x in result.values() for k in ("wrong", "joins", "splits", "unstable"))
        else 0
    )


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
