"""Check mapped hydrogen counts and explicit neighbours against the bracket tokens."""

from collections import Counter
import json
from pathlib import Path
from grant_stereo import require, sha, dump


def discrepancies(pairs, observed, expanded):
    require(all(type(i) == int for row in observed for i in row), "numeric trace")
    expected = []
    for atom, h in pairs:
        expected.append([atom, h, 0, h, h] if expanded else [atom, h, h, 0, 0])
    if observed == expected:
        return []
    if [v[0] for v in observed] != [v[0] for v in expected]:
        return [("maps",)]
    return [(a, b) for a, b in zip(expected, observed, strict=True) if a != b]


def compare(data, capture, out):
    meta = json.loads((data / "meta.json").read_text())
    require(sha(data / "expected.jsonl") == meta["expected"], "cases")
    counts = Counter()
    with (data / "expected.jsonl").open() as cases, capture.open() as trace, out.open(
        "x"
    ) as failures:
        for case, line in zip(cases, trace, strict=True):
            key, pairs = json.loads(case)
            name, *stages = json.loads(line)
            require(name == key, "order")
            counts["cases"] += 1
            if isinstance(stages[-1], str):
                problem = stages.pop()
                counts[problem] += 1
                print(key, len(stages), problem, sep="\t", file=failures)
            else:
                require(len(stages) == 6, "stages")
            for k, values in enumerate(stages):
                differences = discrepancies(pairs, values, k in (2, 3))
                if differences:
                    print(key, k, dump(differences), sep="\t", file=failures)
                    counts[f"{k}/failed"] += 1
                else:
                    counts[f"{k}/matches"] += len(pairs)
    require(counts["cases"] == meta["counts"]["L"] + meta["counts"]["R"], "count")
    return dict(counts=counts, capture=sha(capture), issues=sha(out), checker=sha(Path(__file__)))


if __name__ == "__main__":
    import sys

    print(dump(compare(*map(Path, sys.argv[1:]))))
