"""Challenge relative group inversion across every single-group assignment."""

from collections import Counter
from itertools import product
from common import Path, jar, local, lock, read, require, run, sha, write

probe = Path("validation/regression/RelativeChains.java")


def schedule():
    for n in range(2, 7):
        for group, kind, end, mask in product(
            range(1, 1 << n), ("AND", "OR"), ("Cl", "Br"), range(1 << n)
        ):
            smiles = (
                "Cl"
                + "".join(
                    "[C@@H](F)" if (mask >> i) & 1 else "[C@H](F)" for i in range(n)
                )
                + end
            )
            yield (n, group, kind, end, mask), f"{n} {group} {kind} {smiles}"


def collect(target, lib=jar):
    rows = list(schedule())
    require(len(rows) == 21328, "chain count")
    with target.open("wb") as stream:
        run(
            "java",
            "-Xmx384m",
            "-XX:ActiveProcessorCount=2",
            "-cp",
            lib,
            probe,
            input="".join(s + "\n" for _, s in rows).encode(),
            stdout=stream,
            timeout=600,
        )


def sites(n, end, mask):
    # Upon reversal, every traversal tag changes sense. Only the middle
    # position of an odd chain can have indistinguishable arms.
    bits = f"{mask:0{n}b}"
    half = n // 2
    identical = all(a != b for a, b in zip(bits[:half], bits[::-1]))
    full = (1 << n) - 1
    return full - (1 << half) if n % 2 and end == "Cl" and identical else full


def inspect(lines):
    codes = {}
    for (key, s), line in zip(schedule(), lines, strict=True):
        request, flags, raw, warm = line.rstrip("\n").split("\t")
        n, g, kind, end, m = key
        require(request == s, "request mismatch")
        require(int(flags) == sites(n, end, m), "unexpected stereo centers")
        require(raw and raw == warm, "helper-sensitive result")
        codes[key] = raw
    failed = []
    totals = Counter()
    for (n, g, kind, end, m), code in codes.items():
        other = m ^ g
        if code != codes[n, g, kind, end, other]:
            full = sites(n, end, m) == sites(n, end, other) == (1 << n) - 1
            totals[f"{kind}/{end}/{n}"] += 1
            failed.append(
                dict(n=n, group=g, kind=kind, end=end, mask=m, allCenters=full)
            )
    return dict(records=len(codes), counts=totals, failures=failed)


def controls(lines):
    first = lines[0].split("\t")
    count = 0
    for i, bad in [(0, "bad"), (1, "0"), (2, ""), (3, "other")]:
        changed = first.copy()
        changed[i] = bad
        try:
            inspect(iter(["\t".join(changed), *lines[1:]]))
        except ValueError:
            count += 1
    require(count == 4, "missed control")
    return count


def main():
    build = read(local / "build.json")
    require(
        build["jar"] == sha(jar) and build["inputs"]["pin"] == lock, "run build-java"
    )
    target = local / "relative-chains.json"
    target.unlink(missing_ok=True)
    first, second = [local / f"relative-{i}.tsv" for i in (1, 2)]
    for path in (first, second):
        collect(path)
    require(sha(first) == sha(second), "replay drift")
    lines = first.read_text().splitlines()
    result = inspect(lines)
    write(
        target,
        dict(
            **result,
            negative=controls(lines),
            jar=sha(jar),
            probe=sha(probe),
            comparator=sha(__file__),
            capture=sha(first),
        ),
    )
    print(result["records"], "starts,", len(result["failures"]), "inversion failures")
    require(not result["failures"], "unresolved canonical-006 differences")


if __name__ == "__main__":
    main()
