"""Check the exact ring and stereo streams without using either product generator."""

import argparse
from itertools import zip_longest
from common import Path, local, lock, read, require, sha, write
from ring_corpus import binding
from stereo_chains import bound

rings = ("C", "N", "O", "C(C)", "N(C)")
chains = ("[C@H](F)", "[C@@H](F)", "[C@H](Cl)", "[C@@H](Cl)", "[C@H](Br)", "[C@@H](Br)")


def expected(size, rank, stereo):
    alphabet = chains if stereo else rings
    parts = []
    for _ in range(size):
        rank, digit = divmod(rank, len(alphabet))
        parts.append(alphabet[digit])
    require(rank == 0, "rank outside block")
    body = "".join(reversed(parts))
    if stereo:
        return "C" + body + "C"
    return body[0] + "1" + body[1:] + "1"


def audit(lines, rows, sizes, stereo):
    pairs = zip_longest(lines, rows)
    counts = {}
    for n in sizes:
        total = (6 if stereo else 5) ** n
        for index in range(total):
            line, row = next(pairs, (None, None))
            key = expected(n, index, stereo)
            require(
                line == key + "\n" and row and row.startswith(key + "\t"),
                f"wrong or missing record at size {n}, index {index}",
            )
        counts[str(n)] = total
    require(next(pairs, None) is None, "extra input or output")
    return counts


def controls():
    # Both input and capture are damaged together. The two mixed-marker
    # words have separate identities. The equal-marker pair shares one.
    a, b = "C[C@H](F)[C@H](F)C", "C[C@H](F)[C@@H](F)C"
    require(expected(2, 0, True) == a and expected(2, 1, True) == b, "site order")
    require(expected(3, 75, False) == "C1(C)CC1", "ring closure position")
    good = [expected(2, i, True) for i in range(36)]
    require(good[7] == "C[C@@H](F)[C@@H](F)C", "reversed representation")
    damaged = [
        good[:7] + good[8:],
        good[:7] + [a] + good[8:],
        [b, a] + good[2:],
        good + [a],
    ]
    for trial in damaged:
        try:
            audit((s + "\n" for s in trial), (s + "\tdata\n" for s in trial), [2], True)
        except ValueError:
            continue
        raise ValueError("accepted a damaged stream")
    # A rotation of C1CN1 has the same graph. Detect its omission even
    # when both the input and the Java capture have lost the same row.
    ring = [expected(3, i, False) for i in range(125)]
    require(ring[1] == "C1CN1" and ring[5] == "C1NC1", "rotated ring")
    missing = ring[:5] + ring[6:]
    for raw, captured in [(missing, missing), (ring, missing), (missing, ring)]:
        try:
            audit((s + "\n" for s in raw), (s + "\tdata\n" for s in captured), [3], False)
        except ValueError:
            continue
        raise ValueError("accepted a missing ring traversal")
    return len(damaged) + 3


def check(stereo, limit):
    name = "stereo-chains" if stereo else "rings"
    folder = local / f"{name}-{limit}"
    summary = read(folder / "summary.json")
    raw = folder / ("input.smi" if stereo else "inputs.smi")
    capture = folder / "first.tsv"
    provenance = bound() if stereo else binding()
    for k, v in provenance.items():
        require(summary[k] == v, "stale " + k)
    extended = limit == (6 if stereo else 8)
    if extended:
        require(summary["rdkit"] == "2025.09.3", "missing full comparison")
    require(summary["inputs"] == sha(raw), "input digest")
    require(summary["capture"] == sha(capture) == sha(folder / "repeat.tsv"), "capture")
    sizes = range(2, limit + 1, 2) if stereo else range(3, limit + 1)
    with raw.open(encoding="ascii") as lines, capture.open(encoding="ascii") as rows:
        counts = audit(lines, rows, sizes, stereo)
    require(counts == {k: v["inputs"] for k, v in summary["bySize"].items()}, "blocks")
    return dict(counts=counts, total=sum(counts.values()), summary=sha(folder / "summary.json"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    full = parser.parse_args().full
    output = local / ("order-full.json" if full else "order.json")
    output.unlink(missing_ok=True)
    result = dict(
        script=sha(Path(__file__)),
        pin=lock["sha"],
        controls=controls(),
        rings=check(False, 8 if full else 6),
        stereo=check(True, 6 if full else 4),
    )
    write(output, result)
    print(result["rings"]["total"], "rings and", result["stereo"]["total"], "stereo records")
