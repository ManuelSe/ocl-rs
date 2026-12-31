"""Resolve cross-build differences in index-based stereo observations."""

from collections import Counter
from pathlib import Path
import argparse
import json

from grant_stereo import require, sha, sort_parity


def trace(old, new):
    changes = Counter()
    for a, b in zip(old, new, strict=True):
        if a == b:
            continue
        key, *u = a.rstrip().split("\t")
        other, *v = b.rstrip().split("\t")
        require(key == other and len(u) == len(v) == 6, "record")
        changes["records"] += 1
        for i, (left, right) in enumerate(zip(u, v, strict=True)):
            if left == right:
                continue
            require(i in (2, 3), "direct read")
            for x, y in zip(left.split(","), right.split(","), strict=True):
                if x == y:
                    continue
                s = x.split(":")
                t = y.split(":")
                require(
                    s[:2] == t[:2] and s[1] == "C" and len(s) == len(t) == 7 and s[3] == t[3],
                    "identity",
                )
                p, q = int(s[2]), int(t[2])
                before, after = list(map(int, s[4:])), list(map(int, t[4:]))
                require(sorted(before) == sorted(after) and before != after, "permutation")
                if p in (1, 2):
                    require(
                        q in (1, 2) and sort_parity(before, p) == sort_parity(after, q),
                        "configuration",
                    )
                    changes["flipped" if p != q else "even"] += 1
                else:
                    require(p == q and p in (0, 3), "status")
                    changes["unspecified" if p == 3 else "zero"] += 1
    return changes


def report(root):
    summary = json.loads((root / "summary.json").read_text())
    paths = {}
    for key, data in summary["outcomes"].items():
        path = root / (key + "-ea.tsv")
        require(sha(path) == data["observations"], "capture")
        paths[key] = path
    require(sha(paths["master"]) == sha(paths["pin"]), "reference difference")
    with paths["pin"].open() as pin, paths["combined"].open() as combined:
        changes = trace(pin, combined)
    return dict(changes=changes, summary=sha(root / "summary.json"), audit=sha(Path(__file__)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    print(json.dumps(report(**vars(cli.parse_args())), sort_keys=True, indent=2))
