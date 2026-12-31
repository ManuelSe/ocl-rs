"""Verify double-bond parity on both sides and both slash orientations."""

from collections import Counter
import json
from pathlib import Path
from grant_alkenes import sha, require, dump


def entry(text):
    result = {}
    for record in text.split(",") if text else []:
        a, b, l, r, p, c = map(int, record.split(":"))
        require(a < b and (a, b) not in result, "endpoint order")
        result[a, b] = ([l, r], p, c)
    return result


def compare(root, file, diff):
    meta = json.loads((root / "manifest.json").read_text())
    require(sha(root / "expected.jsonl") == meta["expectations"], "source")
    counts = Counter()
    with (root / "expected.jsonl").open() as refs, file.open() as obs, diff.open("x") as errors:
        for line, row in zip(obs, refs, strict=True):
            e = json.loads(row)
            key, *parts = line.rstrip("\n").split("\t")
            require(int(key) == e["row"], "row ID")
            if parts[-1].startswith("!"):
                code = parts.pop()
                print(key, code, file=errors, sep="\t")
                counts[code] += 1
            else:
                require(len(parts) == 8, "missing observation")
            for stage, part in enumerate(parts):
                got = entry(part)
                for pair, outer, p, q in e["sites"]:
                    target = (p, q)[stage % 2]
                    value = got.get(tuple(pair))
                    if value == (outer, target, target):
                        counts["EZ"[target - 1]] += 1
                    else:
                        print(
                            key,
                            stage,
                            dump(pair),
                            dump(outer),
                            target,
                            dump(value),
                            sep="\t",
                            file=errors,
                        )
                        counts["difference"] += 1
    return dict(counts=counts, trace=sha(file), mismatch=sha(diff), audit=sha(Path(__file__)))


if __name__ == "__main__":
    import sys

    print(dump(compare(*map(Path, sys.argv[1:]))))
