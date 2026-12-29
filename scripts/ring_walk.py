"""Independent isometric-cycle counts for CCD development timeout diagnostics."""

from collections import Counter, deque
from itertools import combinations, permutations
from pathlib import Path
import argparse

from ccd_shortcuts import inputs, summarize
from common import loads, require


def distances(g):
    out = {}
    for root in g:
        q = deque([root])
        d = out[root] = {root: 0}
        while q:
            v = q.popleft()
            for w in g[v]:
                if w not in d:
                    d[w] = d[v] + 1
                    q.append(w)
    return out


def cycles(g, limit=100):
    dist = distances(g)

    def extend(path, low, high):
        j = len(path)
        if j >= high:
            return
        for v in g[path[-1]]:
            if v <= path[0] or v in path:
                continue
            lo, hi = max(low, j + 1), high
            # Each shorter return arc fixes the circumference exactly.
            for i, u in enumerate(path):
                span = j - i
                d = dist[u][v]
                if d == span:
                    lo = max(lo, 2 * span)
                else:
                    lo = max(lo, d + span)
                    hi = min(hi, d + span)
                if lo > hi:
                    break
            if lo <= hi:
                if lo == j + 1 and path[0] in g[v] and j >= 2 and path[1] < v:
                    yield path + (v,)
                yield from extend(path + (v,), lo, hi)

    for start in g:
        yield from extend((start,), 3, min(limit, len(g)))


def controls():
    edges = list(combinations(range(5), 2))
    for mask in range(1 << len(edges)):
        g = {v: set() for v in range(5)}
        for i, (u, v) in enumerate(edges):
            if mask >> i & 1:
                g[u].add(v)
                g[v].add(u)
        # Up to five vertices a shorter route is necessarily a chord.
        expected = {
            p
            for n in range(3, 6)
            for p in permutations(g, n)
            if p[0] == min(p)
            and p[1] < p[-1]
            and all(
                g[u].intersection(p) == {p[i - 1], p[(i + 1) % n]}
                for i, u in enumerate(p)
            )
        }
        require(Counter(cycles(g)) == Counter(expected), "small graph mismatch")
    g = {i: {(i + 1) % 6, (i - 1) % 6} for i in range(6)}
    require(list(cycles(g)) == [tuple(range(6))] and not list(cycles(g, 5)), "cutoff")
    g[6] = {0, 3}
    g[0].add(6)
    g[3].add(6)
    require(Counter(map(len, cycles(g))) == {5: 2}, "external shortcut")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "pin", "candidate"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    controls()
    ids = inputs(args.reference)
    old, new = [summarize(ids, f)["timeouts"] for f in (args.pin, args.candidate)]
    require(set(new) <= set(old), "new timeout")
    with args.reference.open() as refs, args.pin.open() as pin, args.candidate.open() as other:
        for src, a, b in zip(refs, pin, other, strict=True):
            key, *rows = loads(b)
            if key not in old:
                require(a == b, "changed observations " + key)
                continue
            row = loads(src)
            g = {i: set() for i, x in enumerate(row["atoms"]) if x[0] != 1}
            for i, j, _ in row["bonds"]:
                if i in g and j in g:
                    g[i].add(j)
                    g[j].add(i)
            sizes = Counter(map(len, cycles(g)))
            print(
                key,
                sum(sizes.values()),
                max(sizes, default=0),
                [
                    (x["cycles"] - x["shortcut"], x["maximum"])
                    for x in rows
                    if isinstance(x, dict)
                ],
            )
    print(
        "unchanged",
        len(ids) - len(old),
        "recovered",
        len(old) - len(new),
        "pending",
        new,
    )


if __name__ == "__main__":
    main()
