"""Post-hoc rigid-body invariant comparisons of paired five-site frames."""

from collections import Counter
from itertools import combinations
from math import cos, dist, isfinite, radians, sin

from audit_return_angles import PAIRS, PATHS, RAW, STATES, angle, separation, sector
from common import Path, local, read, require, sha, write

EDGES = tuple(combinations(range(5), 2))
REVERSE = tuple(EDGES.index((4 - j, 4 - i)) for i, j in EDGES)
LOCAL = tuple(k for k, (i, j) in enumerate(EDGES) if j - i <= 2)
END = EDGES.index((0, 4))
CUTS = (1e-6, 0.001, 0.01, 0.1, 0.5)
EPS = CUTS[0]


def distances(points):
    require(len(points) == 5 and all(len(p) == 3 for p in points), "frame size")
    result = tuple(dist(points[i], points[j]) for i, j in EDGES)
    require(all(isfinite(v) and v > 0 for v in result), "invalid distance")
    return result


def gaps(a, b, symmetric):
    direct = [abs(u - v) for u, v in zip(a, b, strict=True)]
    mapped = max(direct)
    best = mapped
    if symmetric:
        best = min(mapped, max(abs(a[i] - b[j]) for i, j in enumerate(REVERSE)))
    return max(direct[i] for i in LOCAL), direct[END], mapped, best


def rotate(points, index, degrees):
    # Right-handed rotation about the directed inner bond. Move the distal
    # suffix as one body to preserve every bond length and valence angle.
    origin, end = points[index:index+2]
    radius = dist(origin, end)
    axis = tuple((v - u) / radius for u, v in zip(origin, end))
    c, s = cos(radians(degrees)), sin(radians(degrees))
    out = list(points[:index+2])
    for point in points[index+2:]:
        r = tuple(x - y for x, y in zip(point, origin))
        projection = sum(x*y for x, y in zip(axis, r))
        out.append(tuple(origin[i] + c*r[i] + (1-c)*projection*axis[i]
                         + s*(axis[i-2]*r[i-1] - axis[i-1]*r[i-2])
                         for i in range(3)))
    return out


def substitute(source, target):
    ds, angles, points = source
    for i, (u, v) in enumerate(zip(angles, target[1]), 1):
        points = rotate(points, i, v - u)
    changed = distances(points)
    require(max(abs(ds[i] - changed[i]) for i in LOCAL) < 1e-10, "local deformation")
    for i, value in enumerate(target[1]):
        require(separation(angle(*points[i:i+4]), value) < 1e-8, "wrong rotation")
    return changed[END]


def controls():
    p = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 2, 1)]
    a = distances(p)
    moved = distances([(7 - y, x - 2, z + 1) for x, y, z in p])
    require(gaps(a, moved, False) == (0, 0, 0, 0), "rigid motion")
    b = distances(p[::-1])
    require(gaps(a, b, True)[3] == 0 and gaps(a, b, False)[3] > EPS, "end exchange")
    # Rotating the last bond about z keeps bonds and 1,3 distances constant.
    changed = distances(p[:-1] + [(0, 1, 1)])
    local_gap, end, _, best = gaps(a, changed, True)
    require(local_gap == 0 and end > EPS and best > EPS, "torsional change")
    require(gaps(a, distances(p[:-1] + [(1, 3, 1)]), True)[0] > EPS, "bond change")
    require(a == distances([(x, y, -z) for x, y, z in p]), "reflection limitation")


def parse(words, path, molecule, state):
    if state == 9:
        require(words == ["exhausted"], "unexpected pose")
        return None
    require(len(words) == 30, "wrong length")
    elements = [int(words[4*i]) for i in path]
    require(elements == [6]*4 + [17 if molecule else 6], "element order")
    bonds = [int(x) for x in words[20:]]
    require(bonds == [int(abs(path.index(i) - path.index(j)) == 1) for i, j in EDGES],
            "chain bonds")
    points = [tuple(map(float, words[4*i+1:4*i+4])) for i in path]
    ds = distances(points)
    angles = angle(*points[:4]), angle(*points[1:])
    require(3*sector(angles[0]) + sector(angles[1]) == state, "sector")
    return ds, angles, points


def compare():
    counts = Counter()
    peaks = {}
    decomposition = Counter()
    with RAW.open() as raw:
        for line in STATES.read_text().splitlines():
            seed, states = line.split()
            require(len(states) == 80, "wrong slots")
            for j in range(8):
                mode = str(2 + j//4)
                mol = j%4//2
                name = PAIRS[mol][j%2]
                if j%2 == 0:
                    left = []
                for slot in range(10):
                    row = next(raw).split()
                    require(row[:4] == [mode, str(slot + 1), seed, name], "key")
                    frame = parse(row[4:], PATHS[j%4], mol, int(states[10*j+slot]))
                    if j%2 == 0:
                        left.append(frame)
                        continue
                    other = left[slot]
                    require((frame is None) == (other is None), "asymmetric exhaustion")
                    if frame is None:
                        counts[mode, mol, "exhausted"] += 1
                        continue
                    degree = max(separation(u, v) for u, v in zip(frame[1], other[1]))
                    require(abs(degree - round(degree)) < 1e-4, "nonintegral angle")
                    ds = gaps(other[0], frame[0], mol == 0)
                    key = mode, mol, str(round(degree))
                    counts[key] += 1
                    if degree > 1e-4:
                        for src, dst in ((frame, other), (other, frame)):
                            rotated = substitute(src, dst)
                            effect = rotated - src[0][END]
                            residual = dst[0][END] - rotated
                            decomposition["swaps"] += 1
                            decomposition["abovePointOne"] += abs(effect) > 0.1
                            decomposition["sameDirection"] += effect * (effect + residual) > 0
                            decomposition["largestResidual"] = max(
                                decomposition["largestResidual"], abs(residual))
                    for metric, value in zip(("local", "end", "mapped", "best"), ds):
                        for limit in CUTS:
                            if value > limit:
                                counts[*key, metric, limit] += 1
                        if metric not in peaks or value > peaks[metric]["value"]:
                            peaks[metric] = dict(value=value, seed=seed, mode=mode,
                                                 compound=mol, slot=slot+1)
        require(next(raw, None) is None, "extra rows")
    return dict(substitution=dict(decomposition), counts=[[*k, v] for k, v in sorted(counts.items())], maxima=peaks)


def main():
    controls()
    files = (RAW, STATES, Path(__file__), Path("scripts/audit_return_angles.py"),
             Path("scripts/audit_return_depth.py"), Path("scripts/common.py"))
    before = {p.name: sha(p) for p in files}
    recorded = read("reports/return-angles.json")["inputs"]
    for p in (RAW, STATES):
        require(before[p.name] == recorded[p.name], "wrong archive")
    result = compare()
    require(before == {p.name: sha(p) for p in files}, "input drift")
    write(local / "return-distances.json", dict(inputs=before, cuts=CUTS, **result))
    print(result)


if __name__ == "__main__":
    main()
