"""Replay complete seeded streams in independent JVMs. Keep observations provisional."""

import math
import os
from copy import deepcopy
from statistics import median

from common import jar, loads, local, lock, pilot, read, require, run, sha, write

protocol = "validation/ensembles/protocol.json"


def finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def validate(p, rows):
    require(p["pin"] == lock["sha"], "ensemble pin")
    bins = rows[0]
    n = p["draws"]
    radius = math.sqrt(math.log(6 / p["familyError"]) / (2 * n))
    require(
        len(bins) == 3
        and sum(bins) == n
        and all(
            type(x) == int
            and x >= 0
            and abs(x / n - 1 / 3) + radius < p["equivalenceMargin"]
            for x in bins
        ),
        "proposal distribution",
    )
    results = []
    pos = 1
    for case in p["cases"]:
        for mode in p["strategies"] if case["rotors"] else [3]:
            batch = []
            counts = []
            for seed in p["strategySeeds"]:
                require(pos < len(rows), "missing stream")
                name, method, key, frames = rows[pos]
                pos += 1
                require((name, method, key) == (case["id"], mode, seed), "stream order")
                require(0 < len(frames) <= p["maxReturned"], "frame count")
                counts.append(len(frames))
                for f in frames:
                    require(
                        set(f)
                        == {
                            "xyz",
                            "minSeparation",
                            "torsion",
                            "volume",
                            "energy",
                            "relaxed",
                        },
                        "frame fields",
                    )
                    pts = f["xyz"]
                    require(
                        len(pts) == len(case["atoms"]) + case["hydrogens"]
                        and all(len(t) == 3 and all(map(finite, t)) for t in pts),
                        "coordinates",
                    )
                    distance = min(
                        math.dist(u, v) for i, u in enumerate(pts) for v in pts[:i]
                    )
                    require(
                        distance > 0.7
                        and finite(f["minSeparation"])
                        and abs(distance - f["minSeparation"]) < 1e-10,
                        "separation",
                    )
                    if name in ("positive", "negative"):
                        require(
                            f["torsion"] is None
                            and finite(f["volume"])
                            and f["volume"] * (1 if name == "positive" else -1) > 0.1,
                            "handedness",
                        )
                    else:
                        require(f["volume"] is None and finite(f["torsion"]), "torsion")
                    a, b = f["energy"], f["relaxed"]
                    if case["rotors"]:
                        require(finite(a) and finite(b) and b <= a + 1e-8, "relaxation")
                    else:
                        require(a is b is None, "unexpected energy")
                    batch.append(f)
            summary = dict(case=case["id"], strategy=mode, framesPerSeed=counts)
            for field in ["minSeparation", "volume", "torsion", "energy", "relaxed"]:
                values = [f[field] for f in batch if f[field] is not None]
                if values:
                    summary[field] = dict(min=min(values), max=max(values))
                    if field != "torsion":
                        summary[field]["median"] = median(values)
            results.append(summary)
    require(pos == len(rows), "extra stream")
    return dict(
        proposals=bins,
        radius=radius,
        streams=pos - 1,
        frames=sum(sum(r["framesPerSeed"]) for r in results),
        results=results,
    )


def capture():
    p = read(protocol)
    cp = os.pathsep.join(
        [
            str((pilot / "target/test-classes").resolve()),
            str((pilot / "target/classes").resolve()),
            (pilot / "target/cp").read_text().strip(),
        ]
    )
    paths = [local / f"ensemble-{i}.jsonl" for i in [1, 2]]
    for path in paths:
        with path.open("w") as out:
            run(
                "java",
                "-Xmx768m",
                "-ea",
                "-cp",
                cp,
                "EnsembleTest",
                cwd=pilot,
                stdout=out,
                timeout=240,
            )
    require(sha(paths[0]) == sha(paths[1]), "non-reproducible ensembles")
    rows = list(map(loads, paths[0].read_text().splitlines()))
    report = validate(p, rows)
    for change in [
        lambda r: r.pop(),
        lambda r: r[1][3].clear(),
        lambda r: r[1][3][0]["xyz"][0].__setitem__(0, math.nan),
        lambda r: r[1][3][0].update(relaxed=r[1][3][0]["energy"] + 1),
        lambda r: r[-1][3][0].update(volume=1),
    ]:
        damaged = deepcopy(rows)
        change(damaged)
        try:
            validate(p, damaged)
        except ValueError:
            continue
        raise AssertionError("accepted damaged ensemble")
    report.update(
        pin=p["pin"],
        jar=sha(jar),
        protocol=sha(protocol),
        capture=sha(paths[0]),
        status="provisional",
    )
    write(local / "ensembles.json", report)
    print(report["streams"], "streams", report["frames"], "frames", report["capture"])
