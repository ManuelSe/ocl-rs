"""Post-hoc angular differences inside the return-depth sectors. Local captures required."""

from collections import Counter
import math

from audit_return_depth import PAIRS, PATHS
from common import Path, local, read, require, sha, write

RAW = local / "return-depth-1.txt"
STATES = Path("reports/return-depth.txt")
STOPS = Path("reports/return-stops.txt")


def delta(u, v):
    return [x - y for x, y in zip(u, v, strict=True)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def angle(a, b, c, d):
    # Gram determinant and oriented scalar triple, without forming the plane normals.
    x, axis, y = delta(a, b), delta(c, b), delta(d, c)
    length2 = dot(axis, axis)
    product = dot(x, y)*length2 - dot(x, axis)*dot(axis, y)
    triple = sum(axis[i]*(x[i-2]*y[i-1] - x[i-1]*y[i-2]) for i in range(3))
    require(length2 > 0 and math.hypot(product, triple) > 1e-12, "undefined torsion")
    return math.degrees(math.atan2(triple*math.sqrt(length2), product))


def separation(x, y):
    return abs(math.remainder(x-y, 360))


def sector(value):
    return 0 if abs(value) > 120 else 1 if value > 0 else 2


def calculate():
    selected = {tuple(s.split()[:3]) for s in STOPS.read_text().splitlines()}
    totals, differences, deviations = Counter(), Counter(), Counter()
    clearance = 180
    with RAW.open() as raw:
        for line in STATES.read_text().splitlines():
            seed, expected = line.split()
            for j in range(8):
                start = 10*j
                mode = str(2 + j//4)
                path = PATHS[j%4]
                molecule = j%4//2
                name = PAIRS[molecule][j%2]
                if j%2 == 0:
                    previous = []
                for slot in range(10):
                    words = next(raw).split()
                    require(words[:4] == [mode, str(slot+1), seed, name], "record order")
                    state = int(expected[start + slot])
                    if state == 9:
                        require(words[4:] == ["exhausted"], "extra pose")
                        continue
                    require(len(words) == 34, "missing pose")
                    p = [list(map(float, words[5+4*i:8+4*i])) for i in path]
                    pair = angle(*p[:4]), angle(*p[1:])
                    code = 3*sector(pair[0]) + sector(pair[1])
                    require(state == code, "sector disagreement")
                    totals["poses"] += 1
                    totals["swapped"] += 3*sector(pair[1])+sector(pair[0]) != code
                    totals["mirror"] += 3*sector(-pair[0])+sector(-pair[1]) != code
                    offset = False
                    for a, peak in zip(pair, (68, 65 if molecule else 68)):
                        clearance = min(clearance, abs(a), abs(120-abs(a)))
                        if min(abs(abs(a)-peak), 180-abs(a)) > 1e-4:
                            offset = True
                            deviations[round(abs(a))] += 1
                    if offset:
                        totals["chlorineOffset" if molecule else "pentaneOffset"] += 1
                    if (seed, mode, name) in selected:
                        totals["selected"] += 1
                        totals["selectedOffset"] += offset
                    if j%2 == 0:
                        previous.append(pair)
                    else:
                        gap = max(separation(x, y) for x, y in zip(previous[slot], pair))
                        require(abs(gap-round(gap)) < 1e-4, "non-integral paired difference")
                        differences[mode, molecule, round(gap)] += 1
        require(next(raw, None) is None, "extra records")
    return dict(totals=dict(totals), differences=sorted([*k, v] for k,v in differences.items()),
                offPeakAngles=sorted(deviations.items()), minimumBoundaryDegrees=clearance)


def main():
    files = (RAW, STATES, STOPS, Path(__file__), Path("scripts/audit_return_depth.py"))
    before = {p.name: sha(p) for p in files}
    require(before[RAW.name] == read("reports/return-depth.json")["raw"], "wrong capture")
    result = calculate()
    require(before == {p.name: sha(p) for p in files}, "changed inputs")
    write(local/"return-angles.json", dict(inputs=before, **result))
    print(result)


if __name__ == "__main__":
    main()
