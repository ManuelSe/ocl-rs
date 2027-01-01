"""Independently apply rigid transforms and integrate equal radial Gaussian products."""

import hashlib
import json
import math
from pathlib import Path
import struct
import sys
from collections import Counter

SCALE = (1000, 1030, 1050, 1075, 1090, 1100, 1110, 1120, 1130, 1140, 1150, 1200)
BASE = ((-2, 0, 0), (0, -1, 1), (1, 0, -1), (1, 1, 0))
RADIUS = struct.unpack("!f", struct.pack("!f", 1.77))[0]
K = 2.41798793102 / (2 * RADIUS**2)
LIMIT = 3.2**2
SCORE_TOL = 5.1e-5


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


def transform(points, frame):
    check(len(frame) == 12 and all(math.isfinite(f) for f in frame), "frame")
    origin = frame[:3]
    cols = [tuple(frame[3 * i + j] - origin[j] for j in range(3)) for i in range(1, 4)]
    for i, u in enumerate(cols):
        for j, v in enumerate(cols):
            check(abs(dot(u, v) - (i == j)) <= 1e-10, "orthogonality")
    u, v, w = cols
    cross = [u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3)]
    check(abs(dot(w, cross) - 1) <= 1e-10, "handedness")
    return [tuple(b + dot(row, p) for row, b in zip(zip(*cols), origin)) for p in points]


def terms(left, right):
    for u in left:
        for v in right:
            d2 = math.fsum((x - y) ** 2 for x, y in zip(u, v, strict=True))
            yield d2, math.exp(-K * d2)


def assess(milli, turn, index, raw, frame):
    angle = turn * math.pi / 16 if not index else 0.5
    c = math.cos(angle)
    s = math.sin(angle)
    f = 1 if index else milli / 1000
    original = [(x * f * c - y * s, x * f * s + y * c, z) for x, y, z in BASE]
    pose = transform(original, frame)
    ab = list(terms(BASE, pose))
    both = list(terms(BASE, BASE)) + list(terms(original, original))

    def score(bound):
        overlap = math.fsum(t for d, t in ab if d < bound)
        return overlap / (math.fsum(t for d, t in both if d < bound) - overlap)

    exact = score(LIMIT)
    return dict(
        raw=raw,
        exact=exact,
        smooth=score(math.inf),
        kept=[i for i, (d, _) in enumerate(ab) if d < LIMIT],
        residual=abs(raw - exact),
    )


def observations(lines):
    expected = {(s, t, i) for s in SCALE for t in range(32) for i in range(2)}
    out = {}
    for line in lines:
        fields = line.split()
        key = tuple(map(int, fields[:3]))
        check(len(fields) == 16 and key in expected, "pose key")
        expected.remove(key)
        raw, *frame = map(float, fields[3:])
        check(math.isfinite(raw), "score")
        out[key] = assess(*key, raw, frame)
    check(not expected, "missing pose")
    return out


def sign(delta):
    return "higher" if delta > 1e-12 else "lower" if delta < -1e-12 else "same"


def compare(a, b):
    totals = {}
    for index, kind in enumerate(["stretch", "rotation"]):
        counts = Counter()
        differences = {k: [] for k in ("raw", "exact", "smooth")}
        for key in sorted(a):
            if key[-1] != index:
                continue
            u, v = a[key], b[key]
            counts["pairs"] += 1
            counts["cutoffChange"] += int(u["kept"] != v["kept"])
            for k in differences:
                delta = v[k] - u[k]
                differences[k].append(delta)
                counts[k + "-" + sign(delta)] += 1
            counts["opposite"] += int(
                sign(differences["exact"][-1]) + sign(differences["smooth"][-1])
                in ("higherlower", "lowerhigher")
            )
        spans = {k: [min(values), max(values)] for k, values in differences.items()}
        totals[kind] = dict(counts=counts, spans=spans)
    return totals


def summary(root):
    before = ["current26", "union93", "union95-without-line", "union97-without-line"]
    after = ["force-021", "union94", "union95", "union97"]
    records = []
    builds = {}
    for group in (before, after):
        digests = set()
        for name in group:
            for mode in ("ea", "da"):
                raw = (root / f"{name}-{mode}.tsv").read_bytes()
                digest = hashlib.sha256(raw).hexdigest()
                builds[f"{name}-{mode}"] = digest
                digests.add(digest)
        check(len(digests) == 1, "unstable results")
        records.append(observations(raw.decode("ascii").splitlines()))
    results = compare(*records)
    results["example"] = [r[1100, 0, 0] for r in records]
    results["digests"] = builds
    results["maximumResidual"] = max(p["residual"] for r in records for p in r.values())
    results["outside"] = sum(p["residual"] > SCORE_TOL for r in records for p in r.values())
    return results


if __name__ == "__main__":
    results = summary(Path(sys.argv[1]))
    print(json.dumps(results, indent=2, sort_keys=True, allow_nan=False))
    if results["outside"]:
        raise SystemExit(2)
