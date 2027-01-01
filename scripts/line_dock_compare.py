"""Compare line-search trials using the original 3PTB readers."""

from collections import Counter, defaultdict
from pathlib import Path
import sys
import json

import redock_compare as reference
from line_dock_capture import BUILDS, conditions, label
from common import require, sha, read

PAIRS = (("parent", "fixed"), ("before", "after"))


def effect(a, b):
    require(a and b, "empty pose set")
    d = b[0][2] - a[0][2]
    return dict(
        firstScore=b[0][0] - a[0][0],
        firstStrict=b[0][1] - a[0][1],
        firstResonance=d,
        bestResonance=min(x[2] for x in b) - min(x[2] for x in a),
        direction="closer" if d < -1.0e-12 else "farther" if d > 1.0e-12 else "same",
        lost=a[0][2] <= 2 < b[0][2],
        gained=b[0][2] <= 2 < a[0][2],
        strictLost=a[0][1] <= 2 < b[0][1],
        strictGained=b[0][1] <= 2 < a[0][1],
    )


def paired(poses, traces, receptors):
    groups = defaultdict(Counter)
    deltas = {}
    for a, b in PAIRS:
        for name, original in poses.items():
            build, extraction, frame, q, score, steps = name.split("-")
            if build != a:
                continue
            suffix = name[len(build) :]
            other = b + suffix
            left, right = (label((k, extraction, frame)) for k in (a, b))
            require(receptors[left] == receptors[right], "receptor changed")
            row = effect(original, poses[other])
            row["changed"] = traces[name] != traces[other]
            deltas[name] = row
            key = label((a, b, score, steps))
            summary = groups[key]
            summary["pairs"] += 1
            summary[row["direction"]] += 1
            for field in ("lost", "gained", "strictLost", "strictGained", "changed"):
                summary[field] += row[field]
    return deltas, dict(groups)


def analyze(archive, folder):
    manifest = folder / "captures.json"
    digest = sha(manifest)
    inputs = read(manifest)
    require(inputs["builds"] == BUILDS, "build identity")
    base = Path(__file__).resolve().parents[1]
    for path in [
        base / "validation/ensembles/Redock.java",
        base / "docs/line-docking-plan.md",
        base / "scripts/line_dock_capture.py",
        Path("scripts/redock_capture.py"),
        Path("scripts/crystal_pose.py"),
        Path("scripts/ccd_sketch.py"),
        archive / "3PTB.cif",
        archive / "3PTB.pdb",
    ]:
        require(sha(path) == inputs["inputs"][path.name], "different source")
    native, protein = reference.inputs(archive)
    records = inputs["records"]
    schedule = list(conditions())
    require(
        len(records) == len(schedule) == 512 and set(records) == set(map(label, schedule)),
        "conditions",
    )
    poses = {}
    errors = {}
    frames = defaultdict(list)
    receptors = {}
    for key in schedule:
        name = label(key)
        file = folder / (name + ".jsonl")
        require(sha(file) == records[name], "observation")
        obs = reference.observe(file, key, native, protein)
        group = label(key[:-2])
        if "error" in obs:
            errors[name] = obs["error"]
        else:
            receptor = obs["receptor"]
            require(receptors.setdefault(label(key[:3]), receptor) == receptor, "preparation")
            if not frames[group]:
                poses[group] = obs["poses"]
        frames[group].append(records[name])
    require(sha(manifest) == digest, "capture changed")
    variants = {k: len(set(v)) for k, v in frames.items() if len(set(v)) != 1}
    traces = {k: v[0] for k, v in frames.items()}
    complete = not errors and not variants
    differences, groups = paired(poses, traces, receptors) if complete else ({}, {})
    require(not complete or len(poses) == 128 and len(differences) == 64, "pair inventory")
    return dict(
        capture=digest,
        builds=BUILDS,
        comparison=sha(__file__),
        reader=sha(reference.__file__),
        inputs=inputs["inputs"],
        errors=errors,
        variants=variants,
        poses=poses,
        traces=traces,
        receptors=receptors,
        effects=differences,
        summary=groups,
        results=(
            {
                k: reference.summarize([v for name, v in poses.items() if name.startswith(k + "-")])
                for k in BUILDS
            }
            if complete
            else {}
        ),
    )


if __name__ == "__main__":
    report = analyze(*map(Path, sys.argv[1:]))
    print(json.dumps(report, allow_nan=False, indent=2, sort_keys=True))
    if report["errors"] or report["variants"]:
        sys.exit(2)
