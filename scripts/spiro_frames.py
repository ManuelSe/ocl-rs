"""Compare spiro classes by exact distances and oriented volumes."""

from itertools import permutations, product
from pathlib import Path
import sys


def det(a, b, c):
    return sum(x * y for x, y in zip(a, cross(b, c)))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - b[i - 2] * a[i - 1] for i in range(3))


def coordinates(word, t):
    q = [(0, 0, 0), (0, 0, 2), (0, 0, -2), (1, 0, 1), (-1, 0, 1), (0, t, -1), (0, -t, -1)]
    for i, w in enumerate(word):
        a = q[3 + i]
        b = q[1 + i // 2]
        # Halogen displacement in a fixed normal direction. With zero at the junction,
        # the oriented volume for (junction,site,bridge,halogen) is always 2*w.
        f = tuple(x + y * w // 2 for x, y in zip(a, cross(a, b)))
        require(det(a, b, f) == 2 * w, "volume")
        q.append(f)
    return q


def distance(q, i, j):
    return sum((x - y) ** 2 for x, y in zip(q[i], q[j]))


def graph(z):
    edges = set()
    for i in range(4):
        edges.update(((0, 3 + i), (1 + i // 2, 3 + i), (3 + i, 7 + i)))
    for a in permutations((1, 2)):
        for b in permutations(range(3, 7)):
            p = (0,) + a + b + tuple(k + 4 for k in b)
            if z != [z[i] for i in p]:
                continue
            if all((p[i], p[j]) in edges for i, j in edges):
                yield p




def require(ok, message):
    if not ok:
        raise ValueError(message)


def frames(z):
    maps = list(graph(z))

    def key(q):
        return min(
            tuple(distance(q, i, j) for i in p for j in p) + (det(*(q[i] for i in p[3:6])),)
            for p in maps
        )

    for word in product((-1, 1), repeat=4):
        for t in (-1, 1):
            q = coordinates(word, t)
            mirror = [(-x, y, z) for x, y, z in q]
            label = "".join("+" if x == 1 else "-" for x in (*word, t))
            yield label, q, key(q), key(q) == key(mirror)


def audit(before, after):
    for halogen in (9, 17):
        z = [6] * 7 + [9] * 2 + [halogen] * 2
        classes = {}
        original = set()
        changed = 0
        wrong = 0
        for label, _, key, meso in frames(z):
            old, new = [next(stream).split() for stream in (before, after)]
            require(old[:2] == new[:2] == [label, str(halogen)], "order")
            require(int(new[2]) == (2 if meso else 4), "reflection")
            require(
                new[3] == str(4 + int(label[0] != label[1] and label[2] != label[3])), "junction"
            )
            require(classes.setdefault(key, new[4]) == new[4], "split")
            original.add(old[4])
            changed += old[4] != new[4]
            wrong += old[2] != new[2]
        require(
            len(classes) == len(set(classes.values())) == (7 if halogen == 9 else 10), "collision"
        )
        require(
            (len(original), changed, wrong) == ((6, 8, 4) if halogen == 9 else (10, 0, 0)),
            "baseline",
        )
        print(halogen, len(original), len(classes), changed, wrong)
    require(not before.readline() and not after.readline(), "extra data")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for halogen in (9, 17):
            z = [6] * 7 + [9] * 2 + [halogen] * 2
            for label, q, *_ in frames(z):
                print(label, *z, *[x for p in q for x in p])
    else:
        with Path(sys.argv[1]).open() as a, Path(sys.argv[2]).open() as b:
            audit(a, b)
