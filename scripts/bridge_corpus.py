"""Exhaustive element assignments on three four-site bridges."""

from collections import Counter
import itertools
import math
import os
from tempfile import TemporaryDirectory

from common import Path, jar, local, require, run, sha, write

PROBE = Path("validation/regression/FourSiteBridges.java")
N = 4 * 3**12


def keys():
    for a, b in itertools.product("CN", repeat=2):
        for middle in itertools.product("CNO", repeat=12):
            yield a + b + "".join(middle)


def orbit(key):
    paths = [key[i:i+4] for i in (2, 6, 10)]
    return min(key[:2] + "".join(sorted(paths)),
               key[1::-1] + "".join(sorted(p[::-1] for p in paths)))


def cardinality():
    words = 3**4
    palindrome = 3**2
    triples = math.comb(words + 2, 3)
    fixed = math.comb(palindrome + 2, 3) + palindrome * ((words - palindrome) // 2)
    return 2*triples + fixed


def compare(source, schedule):
    ids, groups = {}, {}
    multiplicities = Counter()
    valences = str.maketrans("CNO", "210")
    for key in schedule:
        row = source.readline().rstrip("\n").split("\t")
        require(len(row) == 3 and row[0] == key and row[2], f"missing or invalid row {key}")
        h = key[:2].replace("C", "1").replace("N", "0") + key[2:].translate(valences)
        require(row[1] == h, f"hydrogen count {key}")
        expected = orbit(key)
        observed = row[2]
        require(ids.setdefault(observed, expected) == expected, f"collision {key}")
        require(groups.setdefault(expected, observed) == observed, f"split {key}")
        multiplicities[expected] += 1
    require(not source.readline(), "extra row")
    return Counter(multiplicities.values())


def study(probe=PROBE, candidate=jar):
    folder = local / "bridges"
    folder.mkdir(parents=True, exist_ok=True)
    file = folder / "inputs.txt"
    with file.open("w") as out:
        out.writelines(key + "\n" for key in keys())
    hashes = []
    with TemporaryDirectory() as build:
        run("javac", "-proc:none", "-cp", candidate, "-d", build, probe)
        for reverse in ("false", "true"):
            path = folder / f"{reverse}.tsv"
            with file.open("rb") as source, path.open("wb") as target:
                run("java", "-ea", "-XX:ActiveProcessorCount=2", "-Xmx512m", "-cp",
                    os.pathsep.join([build, str(candidate)]), "FourSiteBridges", reverse,
                    stdin=source, stdout=target, timeout=900)
            hashes.append(sha(path))
    require(hashes[0] == hashes[1], "index or bond ordering changed the capture")
    with path.open() as source:
        distribution = compare(source, keys())
    require(sum(distribution.values()) == cardinality(), "class count")
    require(sum(n*k for k, n in distribution.items()) == N, "total count")
    require(all(12 % k == 0 for k in distribution), "impossible orbit size")
    return dict(probe=sha(probe), jar=sha(candidate), inputs=sha(file), capture=hashes[0],
                records=N, classes=cardinality(), multiplicities=dict(distribution))


if __name__ == "__main__":
    result = study()
    write(local / "bridge-corpus.json", result)
    print(result)
