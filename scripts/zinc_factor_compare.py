"""Compare all subsets with four earlier captures of the same linked zinc condition."""

import json
from pathlib import Path
import sys

from zinc_factors import BASE, REVISIONS, CODE, PROBES, digest, require
from zinc_compare import archive_data, evaluate
from zinc_audit import measure, native


def assess(src, mask, steps, data, check, site_models, largest):
    raw = list(map(json.loads, src.read_text().splitlines()))
    require(raw[1][0] == "nitrogen", "site data")
    model = int(mask == 32 or mask & 1)
    require(site_models.setdefault(model, raw[1:3]) == raw[1:3], "changed receptor")
    del raw[1]
    obs = evaluate(raw, (str(mask), "detached", "cif", -1, "IDOSCORE", steps), data)
    require(obs.get("missing") == 0 and obs["site"]["degree"] == 3, "pose count or links")
    for row, pose in zip(raw[3:-1], obs["poses"], strict=True):
        for field, other in zip(
            ("rmsd", "wrong", "distance", "error"),
            measure(row[3], -1, "cif", check),
            strict=True,
        ):
            delta = abs(float(other) - pose[field])
            require(delta <= 1e-12, "distance " + field)
            largest = max(largest, delta)
    return obs["poses"], largest


def compare(archive, folder, original, pair):
    ticket = folder / "captures.json"
    binding = json.loads(ticket.read_text())
    require(binding["base"] == BASE and binding["revisions"] == REVISIONS, "patch revisions")
    for src in [
        CODE,
        PROBES / "ZincPose.java",
        PROBES / "ZincPreparation.java",
        archive / "3HS4.cif",
    ]:
        require(binding["inputs"][src.name] == digest(src), "source")
    captures = binding["results"]
    require(set(captures) == set(map(str, range(33))), "subset inventory")
    prior = {}
    paths = {}
    failures = {}
    for mask, build, root in [
        (0, "parent", pair),
        (1, "fixed", pair),
        (30, "combined", original),
        (31, "nitrogen", original),
    ]:
        manifest = json.loads((root / "captures.json").read_text())
        paths[mask] = root, build
        prior[mask] = [
            manifest["records"][f"{build}-detached-cif--1-IDOSCORE-{steps}-ea-1"]
            for steps in (0, 12)
        ]
    data = archive_data(archive)
    check = native(archive)
    measures = {}
    source_sets = {}
    site_models = {}
    largest = 0
    for mask in range(33):
        item = captures[str(mask)]
        require(len(item["files"]) == (0 if mask in (0, 32) else 6), "source file count")
        files = item["files"]
        if files:
            for src, value in files.items():
                bits = {
                    "DockingUtils.java": 1,
                    "LigandPose.java": 6,
                    "SmoothingSplineInterpolator.java": 8,
                    "StatisticalTorsionPotential.java": 8,
                    "InteractionDistanceStatistics.java": 8,
                    "DistanceRule.java": 16,
                }
                path = Path(src).name
                require(path in bits, "unexpected source")
                group = source_sets.setdefault(path, {})
                require(
                    group.setdefault(mask & bits[path], value) == value, "unrelated source change"
                )
        records = item["records"]
        require(len(records) == 4, "run count")
        for i, steps in enumerate([0, 12]):
            key = f"{mask}-{steps}"
            src = folder / (key + "-ea.jsonl")
            signature = digest(src)
            require(
                signature
                == digest(folder / (key + "-da.jsonl"))
                == records[key + "-ea"]
                == records[key + "-da"],
                "assertion modes",
            )
            if mask in prior:
                root, build = paths[mask]
                prev = root / f"{build}-detached-cif--1-IDOSCORE-{steps}-ea-1.jsonl"
                require(digest(prev) == prior[mask][i], "damaged prior")
                if signature != prior[mask][i]:
                    a, b = (list(map(json.loads, p.read_text().splitlines())) for p in [src, prev])
                    require(
                        len(a) == len(b) == 9 and a[:4] == b[:4] and a[-1] == b[-1],
                        "nonpose difference",
                    )
                    changes = []
                    for rank, (u, v) in enumerate(zip(a[4:8], b[4:8], strict=True), 1):
                        if u == v:
                            continue
                        require(
                            u[3][1] == v[3][1]
                            and [x[:3] for x in u[3][0]] == [x[:3] for x in v[3][0]],
                            "pose graph",
                        )
                        largest_coordinate = max(
                            abs(x - y)
                            for atom, other in zip(u[3][0], v[3][0], strict=True)
                            for x, y in zip(atom[3:], other[3:], strict=True)
                        )
                        changes.append(
                            dict(
                                rank=rank,
                                scoreDifference=u[1] - v[1],
                                largestCoordinateDifference=largest_coordinate,
                            )
                        )
                    failures[key] = dict(prior=digest(prev), changes=changes)
            if mask == 32:
                require(
                    signature == captures["31"]["records"][f"31-{steps}-ea"], "clean Maven build"
                )
            measures[key], largest = assess(src, mask, steps, data, check, site_models, largest)
    require(
        len(source_sets) == 6
        and all(
            len(set(v.values())) == len(v) == (4 if k == "LigandPose.java" else 2)
            for k, v in source_sets.items()
        ),
        "source variants",
    )
    require(site_models[0] != site_models[1], "nitrogen model")
    stats = {}
    for steps in (0, 12):
        passed, near = set(), set()
        for mask in range(32):
            top = measures[f"{mask}-{steps}"][0]
            if top["rmsd"] <= 2:
                near.add(mask)
            if top["error"] <= 0.5:
                passed.add(mask)
        losses = {}
        for bit, name in enumerate(REVISIONS):
            pairs = [(m, m + (1 << bit)) for m in range(32) if not m & (1 << bit)]
            losses[name] = dict(
                lost=[a for a, b in pairs if a in passed and b not in passed],
                gained=[a for a, b in pairs if a not in passed and b in passed],
                different=sum(
                    measures[f"{a}-{steps}"] != measures[f"{b}-{steps}"] for a, b in pairs
                ),
            )
        stats[str(steps)] = dict(
            missedDistance=sorted(set(range(32)) - passed),
            missedRMSD=sorted(set(range(32)) - near),
            both=len(near & passed),
            effects=losses,
        )
    return dict(
        manifest=digest(ticket),
        revisions=REVISIONS,
        comparison=digest(Path(__file__)),
        reader=digest(Path(__file__).with_name("zinc_compare.py")),
        audit=digest(Path(__file__).with_name("zinc_audit.py")),
        maxError=largest,
        stats=stats,
        priorFailures=failures,
        poses=measures,
    )


if __name__ == "__main__":
    result = compare(*map(Path, sys.argv[1:]))
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if result["priorFailures"]:
        sys.exit(2)
