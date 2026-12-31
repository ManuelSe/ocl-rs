"""Enumerate every isotope placement on a planted carbon tree, retaining symmetric duplicates."""

import argparse
import os
from collections import Counter
from tempfile import TemporaryDirectory

import alkanes
from common import Path, local, jar, lock, read, require, run, sha, write

PROBE = Path(__file__).resolve().parents[1] / "validation/regression/LabelledTrees.java"


def expected(maximum):
    # Rooted branches have up to three unordered children. The cycle index of
    # S_3 counts unordered triples independently of the generator's partitions.
    roots, marked, pairs = [0], [0], [1]
    for n in range(1, maximum + 1):
        k = n - 1
        triples = sum(roots[i] * roots[j] * roots[k-i-j]
                      for i in range(1, k) for j in range(1, k-i))
        doubles = sum(roots[i] * roots[k-2*i] for i in range(1, k//2 + 1))
        same = roots[k//3] if k % 3 == 0 else 0
        roots.append(pairs[k] + (triples + 3*doubles + 2*same)//6)
        # The mark is on the root or in exactly one child with at most two siblings.
        marked.append(roots[n] + sum(marked[i] * pairs[k-i] for i in range(1, n)))
        ordered = sum(roots[i] * roots[n-i] for i in range(1, n))
        pairs.append(roots[n] + (ordered + (roots[n//2] if n % 2 == 0 else 0))//2)
    return roots, marked


def encode(tree):
    children = []
    parents = []
    stack = []
    for ch in tree:
        if ch == "(":
            index = len(children)
            children.append([])
            if stack:
                children[stack[-1]].append(index)
                parents.append(stack[-1])
            stack.append(index)
        else:
            require(ch == ")" and stack, "unbalanced tree")
            stack.pop()
    n = len(children)
    require(not stack and n == len(parents) + 1 and all(len(v) <= 3 for v in children), "rooted tree")
    parents.insert(0, n)
    def word(at, mark):
        return ("X" if at == mark else "C") + "".join(sorted(word(i, mark) for i in children[at])) + ")"
    return parents, [word(0, site) for site in range(n)]


def generate(n, source, size, unique):
    trees = alkanes.branches(n)
    require(len(trees) == size, "rooted count")
    words = set()
    with source.open("w", encoding="ascii") as out:
        for tree in trees:
            parents, codes = encode(tree)
            words.update(codes)
            print(",".join(map(str, parents)), ",".join(codes), sep="\t", file=out)
    require(len(words) == unique, "labelled count")


def validate(n, source, capture, classes):
    by_word = {}
    by_id = {}
    multiplicity = Counter()
    with source.open(encoding="ascii") as inputs, capture.open(encoding="ascii") as rows:
        for line in inputs:
            labels = line.rstrip().split("\t")[1].split(",")
            require(len(labels) == n, "isotope positions")
            for atom, ion in ((8, -1), (7, 1)):
                for label in labels:
                    for charge in (0, ion):
                        tag = f"{n}\t{atom}\t{charge}\t{label}"
                        fields = next(rows, "").rstrip("\n").rsplit("\t", 1)
                        require(len(fields) == 2 and fields[0] == tag and fields[1], "output mapping")
                        code = fields[1]
                        require(by_word.setdefault(tag, code) == code, "split orbit")
                        require(by_id.setdefault(code, tag) == tag, "collision")
                        multiplicity[tag] += 1
        require(next(rows, None) is None, "extra row")
    require(len(by_word) == len(by_id) == 4 * classes, "identity count")
    return dict(rows=multiplicity.total(), distinct=len(by_id),
                multiplicities=dict(sorted(Counter(multiplicity.values()).items())))


def collect(limit):
    roots, marked = expected(limit)
    build = read(local / "build.json")
    require(build["jar"] == sha(jar) and build["inputs"]["pin"] == lock, "wrong build")
    result = dict(pin=lock["sha"], jar=build["jar"], generator=sha(alkanes.__file__),
                  comparator=sha(__file__), probe=sha(PROBE), maximum=limit, sizes=[])
    with TemporaryDirectory() as work:
        folder = Path(work)
        library = folder / "reference.jar"
        library.write_bytes(jar.read_bytes())
        require(sha(library) == build["jar"], "changed jar")
        run("javac", "-proc:none", "-cp", library, "-d", work, PROBE, timeout=60)
        for n in range(1, limit+1):
            source = folder / "inputs"
            target = folder / "observations"
            generate(n, source, roots[n], marked[n])
            digest = None
            for flag in ("-ea", "-da"):
                with source.open("rb") as f, target.open("wb") as out:
                    run("java", "-Xmx512m", "-XX:ActiveProcessorCount=2", flag, "-cp",
                        work + os.pathsep + str(library), "LabelledTrees",
                        stdin=f, stdout=out, timeout=1800)
                current = sha(target)
                if digest is None:
                    tally = validate(n, source, target, marked[n])
                    digest = current
                require(digest == current, "assertion mode changed output")
            result["sizes"].append(dict(carbons=n, roots=roots[n], marked=marked[n],
                                        inputs=sha(source), observations=digest, **tally))
            print(n, tally["rows"], tally["distinct"], digest, flush=True)
    result.update(rows=sum(row["rows"] for row in result["sizes"]), distinct=4*sum(marked))
    require(result["rows"] == 4*sum(n*size for n, size in enumerate(roots)), "panel size")
    require(result["distinct"] == sum(row["distinct"] for row in result["sizes"]), "distinct")
    write(local / "labelled-trees.json", result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--carbons", type=int, choices=range(1, 15), default=10)
    collect(parser.parse_args().carbons)
