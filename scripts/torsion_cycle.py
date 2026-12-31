"""Check COD peak limits and strain on a degree grid independently of TorsionDB."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
import re
from pathlib import Path
import sys

BUILDS = (
    "pin",
    "current26",
    "master",
    "release26",
    "union94",
    "torsion-007",
    "torsion-008",
    "torsion-009",
    "torsion-group-006",
    "union95",
)
SPANS = (15, 0, 5, 30)
COD = Path("upstream/openchemlib/src/main/resources/resources/cod")
SWAP = str.maketrans(">+", "<-")
NORM = str.maketrans("<-", ">+")


def names():
    rows = (COD / "torsionID.txt").read_text().splitlines()
    ids = dict.fromkeys(rows)
    for key in rows:
        if key.endswith((">", "+")):
            ids[key[:-1] + key[-1].translate(SWAP)] = None
    if len(rows) != 7382 or len(set(rows)) != 7382 or len(ids) != 7705:
        raise ValueError("COD inventory")
    return tuple(ids)


def parse(lines, keys):
    data = {}
    for i, (line, key) in enumerate(zip(lines, keys, strict=True), 1):
        n, fields, colors = line.split("\t")
        if int(n) != i or len(colors) != 360 or set(colors) - set("0123"):
            raise ValueError("schedule or strain")
        peaks = tuple(tuple(map(int, f.split(","))) for f in fields.split(";"))
        for angle, f, lo, hi in peaks:
            if not 0 <= f <= 32767 or not -360 <= lo <= 720 or not -360 <= hi <= 720:
                raise ValueError("invalid peak fields")
        data[key] = (peaks, colors)
    return data


@lru_cache(maxsize=32768)
def wheel(peaks):
    # Paint integer points. All green intervals take precedence over yellow.
    result = ["3"] * 360
    for pad, color in ((5, "2"), (0, "1")):
        for _, _, lo, hi in peaks:
            for d in range(lo - pad, hi + pad + 1):
                result[d % 360] = color
    return result


@lru_cache(maxsize=32768)
def palette(peaks, sym, reflect):
    values = wheel(peaks)

    def point(d):
        if sym in ("<", ">"):
            return d % 360
        if sym in ("-", "+"):
            return d % 180
        if sym == "=":
            return min(d % 180, -d % 180)
        return abs(d)

    return "".join(values[point(-i if reflect else i)] for i in range(-180, 180))


def rows(name):
    return (COD / ("torsion" + name + ".txt")).read_text().splitlines()


def stored():
    raw = {}
    for key, v, w, r in zip(
        rows("ID"), rows("Angle"), rows("Frequency"), rows("Range"), strict=True
    ):
        if key.endswith(("+", "-", "<", ">")):
            raw[key] = [
                (int(a), int(f), *map(int, re.fullmatch(r"(-?\d+)-(-?\d+)", i).groups()))
                for a, f, i in zip(v.split(","), w.split(","), r.split(","), strict=True)
            ]
    if len(raw) != 2686:
        raise ValueError("periodic records")
    return raw


def predict(points, period, span):
    # Each cluster contains the first and last limits of its contiguous source peaks.
    points = points.copy()
    while span and len(points) > 1:
        gaps = [
            ((b[0] - a[0]) % period, i)
            for i, (a, b) in enumerate(zip(points, points[1:] + points[:1]))
        ]
        gap, i = min(gaps)
        if gap > span:
            break
        a, x, lo, _ = points[i]
        b, y, _, hi = points[(i + 1) % len(points)]
        if a + gap not in (b, b + period) or x + y <= 0:
            raise ValueError("invalid periodic pair")
        center = a + (2 * gap * y + (x + y)) // (2 * (x + y))
        if b < a:
            hi += period
        shift = center // period * period
        points = [p for p in points if p[0] not in (a, b)] + [
            (center - shift, x + y, lo - shift, hi - shift)
        ]
        points.sort()
    return tuple(points) + (
        tuple((a + 180, w, l + 180, r + 180) for a, w, l, r in points) if period == 180 else ()
    )


def audit(keys, data, prior, truth):
    tally = Counter()
    bad = []
    mismatched = []
    for i, key in enumerate(keys, 1):
        peaks, color = data[key]
        old, before = prior[key]
        if key in truth and truth[key] != peaks:
            mismatched.append(i)
        sym = key[-1] if key[-1] in "><+-=" else ""
        signed = sym in ("<", "-")
        norm = key[:-1] + key[-1].translate(NORM)
        use_other = signed and norm in data
        ref = data[norm][0] if use_other else peaks
        group = (
            "generated" if i > 7382 else "paired" if use_other else "single" if signed else "direct"
        )
        if any(not 0 <= a < 360 or not lo <= a <= hi for a, _, lo, hi in peaks):
            bad.append(i)
        expected = palette(ref, sym, use_other)
        tally[group + "Rows"] += 1
        if expected != color:
            tally[group + "Mismatch"] += 1
            tally[group + "Degrees"] += sum(x != y for x, y in zip(expected, color, strict=True))
        tally["weightsAbove100"] += any(p[1] > 100 for p in peaks)
        tally["missing"] += color == "0" * 360
        tally["changedProfiles"] += old != peaks
        tally["changedClasses"] += before != color
        if before != color:
            tally["changedDegrees"] += sum(x != y for x, y in zip(before, color, strict=True))
        if sorted(p[1] for p in peaks) != sorted(p[1] for p in old):
            tally["changedWeights"] += 1
        if any(a[0] >= b[0] for a, b in zip(peaks, peaks[1:])):
            tally["unordered"] += 1
    return dict(sorted(tally.items()), invalid=bad, profileMismatch=mismatched)


def report(folder, keys):
    results = {}
    rows = stored()
    for span in SPANS:
        truth = {
            key: predict(points, 180 if key.endswith(("+", "-")) else 360, span)
            for key, points in rows.items()
        }
        counts = {}
        parent = (folder / f"current26-{span}-ea.tsv").read_bytes()
        prev = parse(parent.decode().splitlines(), keys)
        for build in BUILDS:
            a, b = [(folder / f"{build}-{span}-{mode}.tsv").read_bytes() for mode in ("ea", "da")]
            if a != b:
                raise ValueError("assertion drift")
            digest = sha256(a).hexdigest()
            if digest not in counts:
                data = parse(a.decode().splitlines(), keys)
                counts[digest] = audit(keys, data, prev, truth)
            results[f"{build}-{span}"] = dict(sha256=digest, **counts[digest])
    return results


if __name__ == "__main__":
    table = report(Path(sys.argv[1]), names())
    print(json.dumps(table, indent=2, sort_keys=True))
    if any(v["invalid"] or any(v[k] and k.endswith("Mismatch") for k in v) for v in table.values()):
        sys.exit(2)
