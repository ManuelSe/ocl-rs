"""Development screen for consecutive single-rotor conformer returns."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
from itertools import permutations
import math

from common import Path, jar, local, require, run, sha, write
import powered

probe = Path("validation/ensembles/SequenceProbe.java")
seeds = [
    int.from_bytes(hashlib.sha256(f"ocl-sequence-v1/{i}".encode()).digest()[:6], "big")
    for i in range(8192)
]
names = tuple(powered.cases)
orders = tuple("".join(x) for x in permutations("APN"))
n = len(seeds)
radius = math.sqrt(math.log(48 / 0.01) / (2 * n))


def design():
    require(
        len(set(seeds)) == n and not set(seeds) & {0, 1, *powered.seeds}, "seed overlap"
    )
    require(radius < 0.05, "insufficient precision")
    bound = 1 - 48 * math.exp(-2 * n * (0.05 - radius) ** 2)
    require(bound > 0.99, "insufficient design power")
    return bound


def binding():
    return dict(
        firstReturn=powered.binding(), probe=sha(probe), comparator=sha(__file__)
    )


def collect():
    def shard(start):
        path = local / f"sequence-{start}.part"
        with path.open("wb") as stream:
            run(
                "java",
                "-Xmx256m",
                "-XX:ActiveProcessorCount=2",
                "-cp",
                jar,
                probe,
                *names,
                input="".join(f"{s}\n" for s in seeds[start : start + 512]).encode(),
                stdout=stream,
                timeout=600,
            )
        return path

    with ThreadPoolExecutor(max_workers=3) as pool:
        for i in (1, 2):
            with (local / f"sequence-{i}.txt").open("wb") as stream:
                for path in pool.map(shard, range(0, n, 512)):
                    stream.write(path.read_bytes())
                    path.unlink()


def oriented(line, name):
    # Independent test using the normals of consecutive bond planes.
    fields = line.split()
    a, b, c, d = [
        tuple(map(float, fields[3 + i * 4 : 6 + i * 4])) for i in powered.cases[name]
    ]
    u, v, w = powered.sub(b, a), powered.sub(c, b), powered.sub(d, c)

    def cross(x, y):
        return (
            x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0],
        )

    x, y = cross(u, v), cross(v, w)
    angle = math.degrees(
        math.atan2(math.hypot(*v) * powered.dot(u, y), powered.dot(x, y))
    )
    require(30 < abs(angle) < 90 or abs(angle) > 150, "non-staggered angle")
    return "A" if abs(angle) > 150 else "P" if angle > 0 else "N"


def sequence(lines, seed, name):
    result = ""
    for rank in range(1, 6):
        tag, _, line = next(lines, "").strip().partition(" ")
        require(tag == str(rank), "return index")
        if line == f"{seed} {name} END":
            result += "-"
            continue
        label = "APN"[powered.classify(line, seed, name)]
        require(label == oriented(line, name), "angle mismatch")
        result += label
    return result


def read_rows(lines):
    rows = [tuple(sequence(lines, s, name) for name in names) for s in seeds]
    require(next(lines, None) is None, "extra call")
    return rows


def measure(rows):
    require(len(rows) == n and all(len(r) == 4 for r in rows), "missing block")
    counts = {k: Counter(row[i] for row in rows) for i, k in enumerate(names)}
    failures = {
        k: {seq: num for seq, num in c.items() if seq not in {o + "--" for o in orders}}
        for k, c in counts.items()
    }
    tests = []
    for o in orders:

        def test(label, width, value):
            error = width * radius
            tests.append(
                dict(
                    order=o,
                    contrast=label,
                    effect=value,
                    interval=[value - error, value + error],
                    margin=width * 0.05,
                    passed=abs(value) + error < width * 0.05,
                )
            )

        for k in names[:2]:
            test(k, 1, counts[k][o + "--"] / n - 1 / 6)
        for i in (0, 2):
            effect = sum((r[i] == o + "--") - (r[i + 1] == o + "--") for r in rows) / n
            test(names[i] + " minus " + names[i + 1], 2, effect)
    require(len(tests) == 24, "missing contrast")
    return dict(
        blocks=n,
        calls=n * 20,
        counts=counts,
        unexpected=failures,
        powerLowerBound=design(),
        familyError=0.01,
        tests=tests,
        discordant=[sum(r[i] != r[i + 1] for r in rows) for i in (0, 2)],
        passed=not any(failures.values()) and all(t["passed"] for t in tests),
    )


def controls(first):
    def reject(lines):
        try:
            sequence(iter(lines), seeds[0], names[0])
        except ValueError:
            return
        raise AssertionError("altered return accepted")

    reject(first[:-1])
    reject(first[::-1])
    reject([first[0].replace(str(seeds[0]), str(seeds[1]), 1), *first[1:]])
    row = first[0].split()
    row[4] = "nan"
    reject([" ".join(row), *first[1:]])
    balanced = [(orders[i % 6] + "--",) * 4 for i in range(n)]
    require(measure(balanced)["passed"], "balanced order rejected")
    for bad in ("AAP--", "AP---", "APNA-", "APN-A"):
        require(not measure([(bad,) * 4, *balanced[1:]])["passed"], "bad termination")
    # Every first-return basin is equally frequent while the second is forced.
    biased = [("APN--", "PNA--", "NAP--")[i % 3] for i in range(n)]
    for j in (0, 2):
        altered = [
            tuple(b if k == j else r[k] for k in range(4))
            for r, b in zip(balanced, biased, strict=True)
        ]
        require(not measure(altered)["passed"], "missed dependence on return order")
    return 10


def inspect():
    first = local / "sequence-1.txt"
    require(sha(first) == sha(local / "sequence-2.txt"), "unstable sequence capture")
    with first.open() as stream:
        checks = controls([next(stream) for _ in range(5)])
    with first.open() as stream:
        report = measure(read_rows(stream))
    return dict(**report, capture=sha(first), rejected=checks)


def main():
    path = local / "conformer-order.json"
    path.unlink(missing_ok=True)
    design()
    inputs = binding()
    collect()
    result = inspect()
    require(inputs == binding(), "changed inputs")
    write(path, dict(**inputs, **result))
    print(result["counts"], result["discordant"])
    require(result["passed"], "inspect the retained sequence results")


if __name__ == "__main__":
    with (local / "sequence.lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        main()
