"""Reconstruct isometric cycles by joining shortest paths opposite the least vertex."""

import itertools
from collections import deque
from common import require


def graph(record):
    labels = [a[0] for a in record["atoms"]]
    g = {v: set() for v, x in enumerate(labels) if x != 1}

    for a, b, t in record["bonds"]:
        require(
            t in (1, 2, 3) and 0 <= a < len(labels) and 0 <= b < len(labels) and a != b,
            "bond",
        )
        if labels[a] == 1 or labels[b] == 1:
            continue
        require(b not in g[a], "parallel edge")
        g[a].add(b)
        g[b].add(a)
    # Cutting leaves cannot affect cycles or shortest paths between vertices on them.
    loose = [v for v, w in g.items() if len(w) < 2]
    while loose:
        v = loose.pop()
        for u in g.pop(v):
            g[u].remove(v)
            if len(g[u]) == 1:
                loose.append(u)
    return g


def distances(g):
    d = {}
    for root in g:
        q = deque([root])
        index = d[root] = {root: 0}
        while q:
            v = q.popleft()
            for w in g[v]:
                if w not in index:
                    index[w] = index[v] + 1
                    q.append(w)
    return d


def isometric(seq, d):
    n = len(seq)
    return all(
        d[u][seq[(i + offset) % n]] == offset
        for i, u in enumerate(seq)
        for offset in range(2, n // 2 + 1)
    )


def edges(seq):
    return frozenset((min(i, j), max(i, j)) for i, j in zip(seq, seq[1:] + seq[:1]))


def enumerate_rings(g, d):
    for root in g:
        if sum(u > root for u in g[root]) < 2:
            continue
        paths = {root: [(root,)]}
        # Breadth-first layers ensure all predecessor lists are complete.
        for u in sorted(d[root], key=lambda v: (d[root][v], v)):
            if u <= root:
                continue
            depth = d[root][u]
            paths[u] = [
                p + (u,)
                for w in g[u]
                if d[root][w] == depth - 1
                for p in paths.get(w, ())
            ]
            if not paths[u]:
                continue
            require(len(paths[u]) < 100000, "excess shortest paths")
            # Even perimeter, two internally disjoint paths ending at u.
            for a, b in itertools.combinations(paths[u], 2):
                if a[1] == b[1] or set(a[1:-1]).intersection(b[1:-1]):
                    continue
                seq = a + b[-2:0:-1]
                if isometric(seq, d):
                    yield edges(seq)
            # Odd perimeter, equal-length paths to the two ends of an edge.
            for v in g[u]:
                if v >= u or d[root][v] != depth:
                    continue
                for a, b in itertools.product(paths[u], paths.get(v, ())):
                    if a[1] == b[1] or set(a[1:]).intersection(b[1:]):
                        continue
                    seq = a + b[:0:-1]
                    if isometric(seq, d):
                        yield edges(seq)


def audit(record, expected):
    g = graph(record)
    actual = list(enumerate_rings(g, distances(g)))
    require(len(actual) == len(set(actual)), "duplicate shortest-path cycle")
    require(
        set(actual) == {edges(c) for c in expected},
        "cycle inventories differ for " + record["id"],
    )
    return max(map(len, actual), default=0)
