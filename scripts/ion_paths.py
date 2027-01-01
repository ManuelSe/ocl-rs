"""Independent bound for vetoed assignments via the largest Hall deficiency."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sys


def require(condition):
    if not condition:
        raise ValueError("invalid veto assignment evidence")


def maximum(n, m, mask):
    allowed = [~(mask >> (i * m)) & ((1 << m) - 1) for i in range(n)]
    deficiency = 0
    for subset in range(1, 1 << n):
        reachable = 0
        for i, row in enumerate(allowed):
            if subset & (1 << i):
                reachable |= row
        deficiency = max(deficiency, subset.bit_count() - reachable.bit_count())
    return n - deficiency


def row(text, n, m, mask):
    a, b, veto, count, left, right = map(int, text.split())
    require((a, b, veto) == (n, m, mask))
    x = list(map(int, str(left).zfill(n + 2)))
    y = list(map(int, str(right).zfill(m + 2)))
    require(len(x) == n + 2 and len(y) == m + 2 and x[:2] == [1, 2] and y[-2:] == [2, 1])
    for numbers in (x, y):
        require(sorted(k for k in numbers if k) == list(range(1, count + 2)))
    for i, label in enumerate(x[2:]):
        if label:
            j = y.index(label)
            require(j < m and not mask & (1 << (i * m + j)))
    return count - 1


def audit(folder):
    files = {}
    records = {}
    for tag in ("current26", "repair", "pin", "master", "union95"):
        data = (folder / f"{tag}-ea.tsv").read_bytes()
        require(data == (folder / f"{tag}-da.tsv").read_bytes())
        files[tag] = sha256(data).hexdigest()
        records[tag] = data
    require(len({files[tag] for tag in files if tag != "repair"}) == 1)
    x, y = (iter(records[tag].splitlines()) for tag in ("current26", "repair"))
    totals = {}
    for n in range(1, 5):
        for m in range(1, 5):
            counts = Counter()
            for mask in range(1 << (n * m)):
                a, b = next(x), next(y)
                bound = maximum(n, m, mask)
                first = row(a, n, m, mask)
                last = row(b, n, m, mask)
                require(first <= bound and last == bound)
                require((a == b) == (first == bound))
                counts["cases"] += 1
                counts["full"] += bound == min(n, m)
                counts["changed"] += first < bound
                counts["newFull"] += first < bound == min(n, m)
                counts["pairsRestored"] += bound - first
            totals[f"{n}x{m}"] = dict(counts)
    require(next(x, None) == next(y, None) == None)
    return dict(files=files, totals=totals)


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), indent=2, sort_keys=True))
