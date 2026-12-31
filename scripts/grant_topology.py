"""Exact labelled graph matching with a separate audit for alternating cycle changes."""

from collections import Counter, defaultdict
import json
from pathlib import Path
from grant_graphs import sha, require, dump


class Graph:
    def __init__(self, raw):
        self.nodes, self.edges = raw
        self.adj = [{} for _ in self.nodes]
        for i, j, w in self.edges:
            require(
                0 <= i < len(self.nodes)
                and 0 <= j < len(self.nodes)
                and i != j
                and j not in self.adj[i]
                and w in (1, 2, 3),
                "edge",
            )
            self.adj[i][j] = self.adj[j][i] = w
        self.tags = [(*atom, len(row)) for atom, row in zip(self.nodes, self.adj, strict=True)]
        self.sig = tuple(sorted(self.tags))

    def color(self, i, mode):
        if mode == "topology":
            return self.tags[i]
        return self.tags[i] + tuple(sorted(self.adj[i].values()))


def matches(a, b, mode):
    if a.sig != b.sig:
        return False
    u, v = ([x.color(i, mode) for i in range(len(x.nodes))] for x in (a, b))
    if len(set(u)) != len(u):
        # Shared colour dictionary keeps identifiers comparable across the graphs.
        # Partition refinement only prunes. A positive result still needs a bijection.
        size = len(set(u))
        while True:
            colors = {}

            def refine(x, labels):
                result = []
                for i, row in enumerate(x.adj):
                    neighbours = tuple(
                        sorted(
                            (labels[j], w if mode == "exact" else int(mode == "cycle" and w == 3))
                            for j, w in row.items()
                        )
                    )
                    result.append(colors.setdefault((labels[i], neighbours), len(colors)))
                return result

            u, v = refine(a, u), refine(b, v)
            if Counter(u) != Counter(v):
                return False
            if len(colors) == size or len(colors) == len(u):
                break
            size = len(colors)
    options = defaultdict(list)
    for i in range(len(b.nodes)):
        options[v[i]].append(i)
    candidates = [options[u[i]] for i in range(len(a.nodes))]
    if not all(candidates):
        return False
    # Every mapped neighbour must have the same image. Equal degrees
    # and a bijection make the reverse adjacency test redundant.
    image = {}
    taken = set()

    def available(i, j):
        if j in taken:
            return False
        for k, w in a.adj[i].items():
            if k in image:
                t = b.adj[j].get(image[k])
                if t is None:
                    return False
                if mode == "exact" and t != w:
                    return False
                if mode == "cycle" and (w == 3) != (t == 3):
                    return False
        return True

    free = []
    for i, choices in enumerate(candidates):
        if len(choices) > 1:
            free.append(i)
        else:
            j = choices[0]
            if not available(i, j):
                return False
            image[i] = j
            taken.add(j)

    def solve():
        if not free:
            return True
        i = min(free, key=lambda k: (len(candidates[k]), -sum(n in image for n in a.adj[k])))
        free.remove(i)
        for j in candidates[i]:
            if available(i, j):
                taken.add(j)
                image[i] = j
                if solve():
                    return True
                del image[i]
                taken.remove(j)
        free.append(i)
        return False

    return solve()


def role(prior, observed, ordered):
    if prior == observed:
        return "exact"
    if len(prior) != len(observed):
        return "count"
    a, b = [[Graph(part) for part in items] for items in (prior, observed)]
    if Counter(x.sig for x in a) != Counter(y.sig for y in b):
        return "labels"

    # Each comparator defines an equivalence relation. Equivalent
    # duplicates may be consumed in any order, once per component.
    def equal(mode):
        pool = b.copy()
        for x in a:
            for j, y in enumerate(pool):
                if ordered and j != 0:
                    return False
                if matches(x, y, mode):
                    pool.pop(j)
                    break
            else:
                return False
        return True

    for mode in ("exact", "cycle", "topology"):
        if equal(mode):
            return mode
    return "connectivity"


def compare(data, capture, out):
    meta = json.loads((data / "meta.json").read_text())
    require(meta["prior"] == sha(data / "prior.jsonl"), "reference")
    counts = Counter()
    n = 0
    with (data / "prior.jsonl").open() as cases, capture.open() as rows, out.open("x") as diff:
        for case, line in zip(cases, rows, strict=True):
            i, prior = json.loads(case)
            j, *stages = json.loads(line)
            require(i == j, "row ID")
            n += 1
            if isinstance(stages[-1], str):
                problem = stages.pop()
                print(i, "exception", problem, sep="\t", file=diff)
                counts[problem] += 1
            else:
                require(len(stages) == 4, "stage count")
            for k, observed in enumerate(stages):
                for h, (ref, obs) in enumerate(zip(prior, observed, strict=True)):
                    status = role(ref, obs, k != 1)
                    counts[f"{k}/{h}/{status}"] += 1
                    if status != "exact":
                        print(i, k, h, status, sep="\t", file=diff)
            if len(stages) == 4:
                counts["mutated" if stages[0] != stages[3] else "unchanged"] += 1
    require(n == meta["counts"]["records"], "record count")
    return dict(
        manifest=sha(data / "meta.json"),
        counts=counts,
        capture=sha(capture),
        diff=sha(out),
        checker=sha(Path(__file__)),
    )


if __name__ == "__main__":
    import sys

    print(dump(compare(*map(Path, sys.argv[1:]))))
