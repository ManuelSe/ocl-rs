"""Measure three-ring-bond nitrogen sites in the CCD development set."""

from collections import Counter, deque
from itertools import combinations
from pathlib import Path
import json
import sys
import math
from ccd import require, sha

REFERENCE = "e1c2affbdff317c20ee888c44b967434bb1855ebcb527604349df9eac67886b2"
VALENCE = {1: 1, 6: 4, 7: 3, 8: 2, 9: 1, 17: 1, 35: 1, 53: 1}


def cycle(adj, site):
    distances = []
    for a, b in combinations(adj[site], 2):
        seen = {a: 0}
        queue = deque([a])
        while queue:
            i = queue.popleft()
            for j in adj[i]:
                if j != site and j not in seen:
                    seen[j] = seen[i] + 1
                    queue.append(j)
        if b not in seen:
            return None
        distances.append(seen[b] + 2)
    return min(distances)


def height(n, a, b, c):
    def minus(p, q):
        return [x - y for x, y in zip(p, q, strict=True)]

    u, v = minus(b, a), minus(c, a)
    norm = [u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3)]
    return abs(math.fsum(x * y for x, y in zip(minus(n, a), norm, strict=True))) / math.hypot(*norm)


def panel(row, counts):
    atoms = row["atoms"]
    edges = row["bonds"]
    if not all(
        z in VALENCE and q == 0 and iso == 0 and None not in xyz for z, iso, q, *xyz in atoms
    ):
        counts["compositionOrCoordinates"] += 1
        return
    if any(t not in (1, 2, 3) for i, j, t in edges):
        counts["unsupportedOrder"] += 1
        return
    adj = [{} for atom in atoms]
    for i, j, t in edges:
        require(i != j and j not in adj[i], "duplicate or loop")
        adj[i][j] = adj[j][i] = t
    if any(sum(adj[i].values()) != VALENCE[a[0]] for i, a in enumerate(atoms)):
        counts["valence"] += 1
        return
    counts["eligible"] += 1
    heavy = {i: n for n, i in enumerate(i for i, x in enumerate(atoms) if x[0] != 1)}
    for i in heavy:
        if atoms[i][0] != 7 or len(adj[i]) != 3:
            continue
        size = cycle(adj, i)
        if size is None:
            continue
        counts["sites"] += 1
        d = height(atoms[i][3:], *(atoms[j][3:] for j in adj[i]))
        links = [(heavy[l], heavy[r], t) for l, r, t in edges if l in heavy and r in heavy]
        yield " ".join(
            map(
                str,
                [
                    row["id"],
                    i,
                    heavy[i],
                    size,
                    d,
                    len(heavy),
                    len(links),
                    *(x for j in heavy for x in (atoms[j][0], *atoms[j][3:])),
                    *(x for link in links for x in link),
                ],
            )
        )


def select(src, out):
    require(sha(src) == REFERENCE, "development reference")
    counts = Counter()
    with src.open() as raw, out.open("w") as writer:
        for line in raw:
            counts["records"] += 1
            for site in panel(json.loads(line), counts):
                print(site, file=writer)
    require(counts["records"] == 41857, "development size")
    return counts


def orientation(fields, focus):
    from decimal import Decimal

    n = int(fields[5])
    tail = fields[7 + 4 * n :]
    adj = sorted(
        j if i == focus else i
        for i, j in zip(map(int, tail[0::3]), map(int, tail[1::3]), strict=True)
        if i == focus or j == focus
    )

    def xyz(i):
        return [Decimal(x) for x in fields[8 + i * 4 : 11 + i * 4]]

    require(len(adj) in (3, 4), "degree")
    origin = xyz(focus if len(adj) == 3 else adj.pop())
    a, b, c = [[x - y for x, y in zip(xyz(i), origin, strict=True)] for i in adj]
    det = sum(a[i] * (b[i - 2] * c[i - 1] - b[i - 1] * c[i - 2]) for i in range(3))
    require(det != 0, "coplanar")
    return 1 if det < 0 else 2


def compare(sites, observed):
    counts = Counter()
    distances = {}
    keys = set()
    for line in sites:
        fields = line.split()
        key = tuple(fields[:2])
        require(key not in keys, "duplicate site")
        keys.add(key)
        rows = []
        for rev, mirror in [(0, 1), (0, -1), (1, 1), (1, -1)]:
            row = next(observed).split()
            require(len(row) == 13 and row[:4] == [*key, str(rev), str(mirror)], "site order")
            require(row[4:6] == [fields[3], "3"], "cycle")
            require(all(row[i] in ("true", "false") for i in (6, 7, 10)), "flags")
            require(row[8] in ("0", "1", "2"), "ambiguous or invalid")
            if row[8] != "0":
                focus = int(fields[2])
                observed_parity = {focus: int(row[9])}
                if row[10] == "true":
                    group = row[12].split(",")
                    require(group[0] == "-" and len(group) == 3, "two-centre group")
                    observed_parity = dict(tuple(map(int, t.split("="))) for t in group[1:])
                    require(
                        len(observed_parity) == 2 and observed_parity.get(focus) == int(row[9]),
                        "group member",
                    )
                else:
                    require(row[12] == "-", "unexpected group")
                flips = set()
                for centre, parity in observed_parity.items():
                    require(parity in (1, 2), "missing member")
                    expected = orientation(fields, centre)
                    # Reversing three neighbours is odd. Reversing four is even.
                    tail = fields[7 + 4 * int(fields[5]) :]
                    degree = (tail[0::3] + tail[1::3]).count(str(centre))
                    if (rev and degree == 3) ^ (mirror == -1):
                        expected = 3 - expected
                    flips.add(parity != expected)
                require(
                    len(flips) == 1 and (row[10] == "true" or False in flips),
                    "signed volume " + str(key),
                )
                counts["invertedGroups"] += True in flips
                counts["orientedFrames"] += 1
            else:
                require(row[12] == "-" and row[9:11] == ["0", "false"], "unassigned parity")
            rows.append(row)
        a, b, c, d = rows
        require(all(r[6:8] == a[6:8] and r[10] == a[10] for r in rows), "bridge flags")
        require(a[11] == c[11] and b[11] == d[11], "identity")
        require(
            a[8] == c[8] and b[8] == d[8] and (a[8] == "0") == (b[8] == "0"), "canonical parity"
        )
        label = "bridge" if a[6] == "true" else "flat" if a[7] == "true" else "other"
        counts[label] += 1
        distances.setdefault(label, []).append(float(fields[4]))
        if a[8] != "0":
            counts["assigned"] += 1
            counts["pseudo"] += a[10] == "true"
            counts["unchangedRankParity"] += a[8] == b[8]
    require(next(observed, None) is None, "extra rows")
    return {"counts": counts, "rangesAngstrom": {k: [min(v), max(v)] for k, v in distances.items()}}


def controls(sites, frames):
    lines = sites.read_text().splitlines()
    values = frames.read_text().splitlines()
    require(len(values) == 4 * len(lines), "frame count")

    def probe(pseudo):
        k = next(
            i
            for i in range(len(lines))
            if values[4 * i].split()[10] == pseudo and values[4 * i].split()[8] != "0"
        )
        return lines[k], values[4 * k : 4 * k + 4]

    def verify(site, rows):
        return compare(iter([site]), iter(rows))

    def invalid(site, rows, error):
        try:
            verify(site, rows)
        except ValueError as exc:
            require(error in str(exc), "wrong failure")
        else:
            raise AssertionError("accepted " + error)

    site, rows = probe("true")
    verify(site, rows)

    def flipped(s, both):
        r = s.split()
        r[9] = str(3 - int(r[9]))
        r[8] = str(3 - int(r[8]))
        parts = ["-"]
        for term in r[12].split(",")[1:]:
            i, x = term.split("=")
            parts.append(i + "=" + (str(3 - int(x)) if both or i == site.split()[2] else x))
        r[12] = ",".join(parts)
        return " ".join(r)

    verify(site, [flipped(s, True) for s in rows])
    invalid(site, [flipped(s, False) for s in rows], "signed volume")
    site, rows = probe("false")
    for index, value, error in [
        (4, "0", "cycle"),
        (5, "2", "cycle"),
        (6, "false", "bridge flags"),
        (9, str(3 - int(rows[0].split()[9])), "signed volume"),
        (11, "changed", "identity"),
    ]:
        damaged = rows[0].split()
        damaged[index] = value
        invalid(site, [" ".join(damaged)] + rows[1:], error)
    invalid(site, rows[::-1], "site order")
    invalid(site, rows + rows, "extra rows")
    return 8


if __name__ == "__main__":
    from tempfile import TemporaryDirectory
    import subprocess

    ref, source, *jars = map(Path, sys.argv[1:])
    require(len(jars) == 3, "pin master combined")
    with TemporaryDirectory() as tmp:
        sites = Path(tmp) / "sites"
        selection = select(ref, sites)
        subprocess.run(
            ["javac", "-proc:none", "-cp", str(jars[0]), "-d", tmp, str(source)], check=True
        )
        captures = {}
        for label, jar in zip(("pin", "master", "combined"), jars, strict=True):
            for option in ["-ea", "-da"]:
                frames = Path(tmp) / (label + option)
                with sites.open("rb") as src, frames.open("wb") as dest:
                    subprocess.run(
                        [
                            "java",
                            option,
                            "-Xmx512m",
                            "-XX:ActiveProcessorCount=2",
                            "-cp",
                            tmp + ":" + str(jar),
                            "CcdBridge",
                        ],
                        stdin=src,
                        stdout=dest,
                        check=True,
                    )
                captures[label + option] = sha(frames)
        require(len(set(captures.values())) == 1, "capture difference")
        with sites.open() as data, frames.open() as stream:
            summary = compare(data, stream)
        print(
            json.dumps(
                dict(
                    selection=selection,
                    sites=sha(sites),
                    reference=REFERENCE,
                    captures=captures,
                    source=sha(source),
                    checker=sha(Path(__file__)),
                    jars=list(map(sha, jars)),
                    summary=summary,
                    negativeControls=controls(sites, frames),
                ),
                sort_keys=True,
                indent=2,
                allow_nan=False,
            )
        )
