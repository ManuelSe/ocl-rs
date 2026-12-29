"""Descriptive comparison of explicit mirror pairs in the pinned COD inputs."""

from fractions import Fraction
from statistics import median
from zipfile import ZipFile

from common import jar, local, require, sha, write


def distance(a, b, offset):
    """Circular transport in degrees with one unit of total mass."""
    n = len(a)
    require(n == len(b) and n > 1 and offset in (0, 1), "shape")
    require(all(type(v) is int and v >= 0 for v in [*a, *b]), "counts")
    left, right = sum(a), sum(b)
    require(left and right, "empty histogram")
    # Conservation fixes consecutive edge flows up to a common circulation.
    flow = 0
    prefix = []
    for j, count in enumerate(a):
        flow += count * right - b[(-j - offset) % n] * left
        prefix.append(flow)
    require(flow == 0, "mass balance")
    centre = sorted(prefix)[n // 2]
    return Fraction(5 * sum(abs(x - centre) for x in prefix), left * right)


def compare(ids, counts):
    require(len(ids) == len(counts) == len(set(ids)), "alignment")
    data = dict(zip(ids, counts))
    result = {}
    for direct, inverse, n in [(">", "<", 72), ("+", "-", 36)]:
        pos = {k[:-1] for k in data if k.endswith(direct)}
        neg = {k[:-1] for k in data if k.endswith(inverse)}
        for k in pos | neg:
            for suffix in [direct, inverse]:
                row = data.get(k + suffix)
                if row is not None:
                    require(
                        len(row) == n and max(row) == 127 and min(row) >= 0,
                        "stored sector",
                    )
        metrics = []
        for k in sorted(pos & neg):
            a, b = data[k + direct], data[k + inverse]
            metrics.append([distance(a, b, i) for i in (0, 1)])
        require(metrics, "no pairs")

        def summary(values):
            return dict(
                median=float(median(values)),
                maximum=float(max(values)),
                zero=values.count(0),
            )

        result[direct] = dict(
            both=len(metrics),
            directOnly=len(pos - neg),
            inverseOnly=len(neg - pos),
            integer=summary([x[0] for x in metrics]),
            half=summary([x[1] for x in metrics]),
            minimum=summary([min(x) for x in metrics]),
        )
    return result


def controls():
    # A five-degree move across the seam, a quarter turn, and split mass.
    x = [0] * 72
    x[0] = 1
    for index, angle in [(0, 0), (1, 5), (18, 90), (36, 180), (71, 5)]:
        y = [0] * 72
        y[index] = 7
        require(distance(x, y, 0) == angle, "point mass")
    require(distance(x, y, 1) == 0, "half-bin reflection")
    y[0] = 7
    require(distance(x, y, 0) == Fraction(5, 2), "split")
    require(distance([1, 2, 3, 4], [1, 4, 3, 2], 0) == 0, "reflection")
    require(distance([1, 2, 3, 4], [4, 3, 2, 1], 1) == 0, "reversal")
    for a, b in [
        ([], []),
        ([1, 1], [2]),
        ([0, 0], [1, 1]),
        ([1, -1], [1, 1]),
        ([1, True], [1, 1]),
    ]:
        try:
            distance(a, b, 0)
        except ValueError:
            continue
        raise AssertionError("invalid histogram accepted")


def main():
    controls()
    before = sha(jar)
    with ZipFile(jar) as z:
        ids = z.read("resources/cod/torsionID.txt").decode().splitlines()
        rows = z.read("resources/cod/torsionBins.txt").decode().splitlines()
    require(len(ids) == 7382, "COD row count")
    result = compare(ids, [[int(v) for v in line.split(",")] for line in rows])
    require(sha(jar) == before, "jar changed")
    print(result)
    write(
        local / "torsion-pairs.json",
        dict(jar=before, script=sha(__file__), results=result),
    )


if __name__ == "__main__":
    main()
