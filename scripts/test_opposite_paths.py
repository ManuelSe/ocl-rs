"""Independent checks by permutation and Floyd-Warshall distances."""

import itertools
from common import require
from opposite_paths import edges, enumerate_rings, distances


def brute():
    verts = range(6)
    possible = list(itertools.combinations(verts, 2))
    cycle = []
    for k in range(3, 7):
        for p in itertools.permutations(verts, k):
            if p[0] != min(p) or p[1] > p[-1]:
                continue
            e = edges(p)
            mask = sum(1 << i for i, x in enumerate(possible) if x in e)
            cycle.append((mask, p, e))
    for n in range(1 << len(possible)):
        mat = [[0 if i == j else 100 for j in verts] for i in verts]
        graph = {v: set() for v in verts}
        for b, (i, j) in enumerate(possible):
            if n & (1 << b):
                mat[i][j] = mat[j][i] = 1
                graph[i].add(j)
                graph[j].add(i)
        for k in verts:
            for i in verts:
                for j in verts:
                    mat[i][j] = min(mat[i][j], mat[i][k] + mat[k][j])
        expected = {
            e
            for m, p, e in cycle
            if m & n == m
            and all(
                mat[u][v] == min(abs(i - j), len(p) - abs(i - j))
                for i, u in enumerate(p)
                for j, v in enumerate(p)
            )
        }
        actual = list(enumerate_rings(graph, distances(graph)))
        require(set(actual) == expected and len(actual) == len(expected), str(n))
    for n in (99, 100, 101, 102, 150, 151):
        g = {i: {(i - 1) % n, (i + 1) % n} for i in range(n)}
        require(
            list(enumerate_rings(g, distances(g))) == [edges(tuple(range(n)))], str(n)
        )
    print(1 << len(possible), len(cycle), "all passed")


if __name__ == "__main__":
    brute()
