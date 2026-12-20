"""Generate carbon trees by centroid decomposition, then challenge Java identities."""

import argparse, itertools, functools
from common import Path, local, lock, jar, read, require, run, sha, write

# Trinajstić et al., Table 1, DOI 10.1351/pac198855020379.
counts = (
    0,
    1,
    1,
    1,
    2,
    3,
    5,
    9,
    18,
    35,
    75,
    159,
    355,
    802,
    1858,
    4347,
    10359,
    24894,
    60523,
    148284,
    366319,
    910726,
)
probe = Path("validation/regression/AlkaneCorpus.java")


def partitions(total, slots, minimum, maximum):
    if total == 0:
        yield ()
    elif slots and total <= slots * maximum:
        for k in range(minimum, min(total, maximum) + 1):
            for rest in partitions(total - k, slots - 1, k, maximum):
                yield (k,) + rest


def combinations(parts):
    pools = []
    for size, group in itertools.groupby(parts):
        pools.append(
            itertools.combinations_with_replacement(branches(size), len(list(group)))
        )
    for selection in itertools.product(*pools):
        yield "".join(itertools.chain.from_iterable(selection))


@functools.cache
def branches(size):
    # A planted carbon subtree already spends one valence on its parent.
    return tuple(
        "(" + s + ")"
        for p in partitions(size - 1, 3, 1, size - 1)
        for s in combinations(p)
    )


def trees(n):
    # One centroid, or a unique edge joining two equal halves.
    for parts in partitions(n - 1, 4, 1, (n - 1) // 2):
        for selection in combinations(parts):
            yield "(" + selection + ")"
    if n % 2 == 0:
        for a, b in itertools.combinations_with_replacement(branches(n // 2), 2):
            yield a[:-1] + b + ")"


def generate(path, maximum):
    with path.open("w") as f:
        for n in range(1, maximum + 1):
            total = 0
            for code in trees(n):
                stack = []
                parents = []
                for ch in code:
                    if ch == "(":
                        parents.append(stack[-1] if stack else -1)
                        stack.append(len(parents) - 1)
                    else:
                        stack.pop()
                require(not stack and len(parents) == n, "tree encoding")
                f.write(",".join(map(str, parents)) + "\n")
                total += 1
            require(total == counts[n], f"C{n} isomer count {total}")


def validate(maximum, trials):
    require(
        read(local / "build.json")["inputs"]["pin"] == lock
        and read(local / "build.json")["jar"] == sha(jar),
        "run build-java",
    )
    # An independently built input list is checked before OCL is invoked.
    folder = local / f"alkanes-{maximum}-{trials}"
    folder.mkdir(exist_ok=True)
    raw = folder / "parents.csv"
    generate(raw, maximum)
    identities = {}
    print("Enumerated", maximum, "carbon sizes", flush=True)
    for name in ("first", "repeat"):
        path = folder / (name + ".tsv")
        with raw.open() as source, path.open("w") as destination:
            run(
                "java",
                "-Xmx1g",
                "-cp",
                jar,
                probe,
                str(trials),
                stdin=source,
                stdout=destination,
                timeout=3600,
            )
        if name == "first":
            with raw.open() as source, path.open() as results:
                for i, (tree, row) in enumerate(zip(source, results, strict=True)):
                    ordinal, n, code = row.rstrip("\n").split("\t")
                    require(
                        i == int(ordinal) and int(n) == tree.count(",") + 1 and code,
                        f"order {i}",
                    )
                    require(
                        code not in identities,
                        f"collision {i} with {identities.get(code)}",
                    )
                    identities[code] = i
            first = sha(path)
            print(len(identities), "distinct identities", flush=True)
        else:
            require(sha(path) == first, "unstable stream")
    require(len(identities) == sum(counts[: maximum + 1]), "identity count")
    result = dict(
        pin=lock["sha"],
        jar=sha(jar),
        probe=sha(probe),
        source=sha(Path(__file__)),
        inputs=sha(raw),
        observations=first,
        counts=counts[1 : maximum + 1],
        structures=len(identities),
        trials=trials,
        buildsPerReplay=trials * len(identities),
    )
    write(folder / "report.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--carbons", type=int, default=13, choices=range(1, len(counts))
    )
    parser.add_argument("--trials", type=int, default=4, choices=range(1, 33))
    args = parser.parse_args()
    validate(args.carbons, args.trials)
