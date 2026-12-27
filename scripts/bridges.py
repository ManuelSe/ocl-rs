"""Exhaustive colored theta graphs. Compare complete identity partitions and ring sizes."""

import argparse
import itertools
import os
import hashlib
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor

from common import Path, local, lock, jar, sha, run, write, require

probe = Path("validation/regression/BridgeCorpus.java")


def profiles(limit):
    for n in range(4, limit + 1):
        for a, b, c in itertools.combinations_with_replacement(range(1, 9), 3):
            if b > 1 and a + b + c == n + 1:
                yield f"{a}{b}{c}"


def words(profile):
    n = sum(map(int, profile)) - 1
    for ends in ("00", "01", "10", "11"):
        for rest in itertools.product("0123", repeat=n - 2):
            yield ends + "".join(rest)


def compare_streams(folder, profile):
    """Keep the first differing synthetic record without retaining large CI files."""
    report = folder / f"replay-{profile}.json"
    report.unlink(missing_ok=True)
    paths = [folder / f"{profile}-{i}.tsv" for i in range(2)]
    digests = [sha(p) for p in paths]
    if digests[0] == digests[1]:
        return digests[0]

    def record(row):
        if row is None:
            return None
        return dict(bytes=len(row), sha256=hashlib.sha256(row).hexdigest(),
                    prefixHex=row[:256].hex())

    with paths[0].open("rb") as first, paths[1].open("rb") as second:
        for number, (a, b) in enumerate(itertools.zip_longest(first, second), 1):
            if a == b:
                continue
            fields = ["profile", "word", "IDCode", "hydrogens", "atomRings", "bondRings"]
            if a is None or b is None:
                changes = ["length"]
            elif a.count(b"\t") != 5 or b.count(b"\t") != 5:
                changes = ["framing"]
            else:
                changes = [name for name, x, y in zip(
                    fields, a.split(b"\t"), b.split(b"\t"), strict=True
                ) if x != y]
            write(report, dict(profile=profile, row=number, differences=changes,
                               input=sha(folder / f"{profile}.tsv"), streams=digests,
                               first=record(a), second=record(b), pin=lock["sha"],
                               jar=sha(jar), probe=sha(probe), script=sha(Path(__file__))))
            raise ValueError(f"Java replay {profile} row {number} {changes} {digests}")
    raise ValueError(f"Java replay {profile} changed during comparison")


def capture(folder, profile):
    raw = folder / (profile + ".tsv")
    with raw.open("w") as stream:
        for w in words(profile):
            stream.write(profile + "\t" + w + "\n")
    for j in range(2):
        out = folder / f"{profile}-{j}.tsv"
        out.unlink(missing_ok=True)
        with raw.open("rb") as source:
            run(
                "java",
                "-ea",
                "-Xmx512m",
                "-XX:ActiveProcessorCount=2",
                "-cp",
                os.pathsep.join([str(folder), str(jar)]),
                "BridgeCorpus",
                out,
                stdin=source,
                timeout=600,
            )
    digest = compare_streams(folder, profile)
    print("Replayed", profile, flush=True)
    return dict(input=sha(raw), output=digest)


def offsets(shape):
    k = 2
    strands = []
    for length in map(int, shape):
        strands.append(range(k, k + length - 1))
        k += length - 1
    return strands


def burnside(shape):
    """Count fixed colorings per automorphism via cycles on internal vertices."""
    strands = offsets(shape)
    total = size = 0
    for arrangement in itertools.permutations(strands):
        if any(len(s) != len(t) for s, t in zip(strands, arrangement)):
            continue
        for reverse in (False, True):
            images = {
                i: j
                for a, b in zip(strands, arrangement)
                for i, j in zip(a, reversed(b) if reverse else b)
            }
            cycles = 0
            while images:
                i = next(iter(images))
                cycles += 1
                while i in images:
                    i = images.pop(i)
            total += (2 if reverse else 4) * 4**cycles
            size += 1
    require(total % size == 0, "non-integral orbit count")
    return total // size


def canonical(shape, colors):
    # Terminals are the only degree-three vertices. After orienting them,
    # the multiset of three directed path strings determines the graph.
    i, j = map(int, shape[:2])
    paths = (colors[2 : i + 1], colors[i + 1 : i + j], colors[i + j :])
    forward = (colors[:2], *sorted(paths))
    backward = (colors[1::-1], *sorted(p[::-1] for p in paths))
    return min(forward, backward)


def sizes(shape):
    lens = list(map(int, shape))
    # Each cycle consists of two distinct paths.
    smallest = [x + min(lens[:i] + lens[i + 1 :]) for i, x in enumerate(lens)]
    atoms = str(min(smallest)) * 2
    bonds = ""
    for ring, length in zip(smallest, lens):
        atoms += str(ring) * (length - 1)
        bonds += str(ring) * length
    return atoms, bonds


def register(mapping, other, key, code):
    require(mapping.setdefault(key, code) == code, "split orbit " + str(key))
    require(other.setdefault(code, key) == key, "merged orbits " + code)


def analyze(folder, shape, seen):
    by_key, by_code = {}, {}
    atom, bond = sizes(shape)
    heads = str.maketrans("01", "10")
    rest = str.maketrans("0123", "2102")
    # Check the output independently of the input product generator. A
    # strictly increasing sequence spanning the finite alphabet is exhaustive.
    n = sum(map(int, shape)) - 1
    previous = ""
    count = 0
    with (folder / (shape + "-0.tsv")).open("r", encoding="ascii") as stream:
        for line in stream:
            top, w, code, h, x, y = line.rstrip("\n").split("\t")
            require(
                top == shape
                and code
                and len(w) == n
                and w > previous
                and set(w[:2]) <= {"0", "1"}
                and set(w[2:]) <= {"0", "1", "2", "3"},
                "missing, reordered or empty record",
            )
            require(x == atom and y == bond, "ring sizes " + shape + " " + w)
            require(
                h == w[:2].translate(heads) + w[2:].translate(rest), "hydrogens " + w
            )
            register(by_key, by_code, canonical(shape, w), code)
            previous = w
            count += 1
    require(count == 4 ** (n - 1), "incomplete coloring space " + shape)
    require(len(by_key) == burnside(shape), "Burnside " + shape)
    require(seen.isdisjoint(by_code), "cross-topology collision " + shape)
    seen.update(by_code)
    return dict(inputs=count, classes=len(by_key), atomRings=atom, bondRings=bond)


def controls():
    # Two path lengths coincide. Swapping these paths or reversing all
    # three should preserve identity. Reversing one alone need not.
    top = "233"
    key = canonical(top, "0101203")
    require(key == canonical(top, "0100312") == canonical(top, "1002130"), "symmetry")
    require(
        key != canonical(top, "0102103") and key != canonical(top, "0101200"),
        "oriented path or isotope",
    )
    require(sizes("123") == ("33344", "333444"), "fused sizes")
    require(burnside("122") == 30, "four-vertex classes")
    for k, c in [(key, "other"), ("distinct", "id")]:
        try:
            register({key: "id"}, {"id": key}, k, c)
        except ValueError:
            continue
        raise ValueError("accepted broken partition")


def reject_damage(folder):
    # Challenge the same reader used for the exhaustive comparison.
    with TemporaryDirectory() as scratch:
        rows = (folder / "122-0.tsv").read_text().splitlines()
        shape, word, code, h, atom, edge = rows[0].split("\t")
        changes = [
            rows[:-1],
            rows + rows[:1],
            rows[::-1],
            rows[:4] + rows[5:],  # 0010 and 0001 share a class
            rows[:4] + rows[3:4] + rows[5:],
            rows[:-1] + [rows[-1].replace("1133", "1134")],
            *[
                "\t".join(fields) + "\n" + "\n".join(rows[1:])
                for fields in (
                    (shape, word, "", h, atom, edge),
                    (shape, word, code, "0" + h[1:], atom, edge),
                    (shape, word, code, h, "4" + atom[1:], edge),
                    (shape, word, code, h, atom, "4" + edge[1:]),
                )
            ],
        ]
        for changed in changes:
            data = changed if isinstance(changed, str) else "\n".join(changed)
            (Path(scratch) / "122-0.tsv").write_text(data + "\n")
            try:
                analyze(Path(scratch), "122", set())
            except ValueError:
                continue
            raise ValueError("accepted damaged replay")
        return len(changes)


def summarize(folder, limit, records):
    controls()
    seen = set()
    expected = {
        f"{a}{b}{c}"
        for a in range(1, limit)
        for b in range(max(a, 2), limit)
        for c in range(b, limit + 2 - a - b)
    }
    require(set(records) == expected, "incomplete path profiles")
    for top in sorted(expected):
        records[top].update(analyze(folder, top, seen))
    return dict(
        pin=lock["sha"],
        jar=sha(jar),
        probe=sha(probe),
        script=sha(Path(__file__)),
        maxAtoms=limit,
        profiles=records,
        inputs=sum(x["inputs"] for x in records.values()),
        classes=len(seen),
        replays=2,
        rejectedRows=reject_damage(folder),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("limit", type=int, choices=range(4, 11))
    parser.add_argument("--jobs", type=int, default=2, choices=range(1, 9))
    args = parser.parse_args()
    dest = local / f"bridges-{args.limit}"
    dest.mkdir(exist_ok=True)
    (dest / "summary.json").unlink(missing_ok=True)
    for stale in dest.glob("replay-*.json"):
        stale.unlink()
    controls()
    run("javac", "-proc:none", "-cp", jar, "-d", dest, probe)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        jobs = {
            s: pool.submit(capture, dest, s)
            for s in reversed(list(profiles(args.limit)))
        }
        report = summarize(dest, args.limit, {s: f.result() for s, f in jobs.items()})
    write(dest / "summary.json", report)
    print(report["inputs"], "inputs,", report["classes"], "classes")


if __name__ == "__main__":
    main()
