"""Test additional rotation and shape changes against the earlier full builds."""

from pathlib import Path
import json
import sys

from zinc_factors import BASE, CODE, EXTENDED, EXTRA, REVISIONS, digest, require
from zinc_factor_compare import assess, compare
from zinc_compare import archive_data
from zinc_audit import native


def extension(archive, first, original, pair, folder):
    initial = compare(archive, first, original, pair)
    base = json.loads((first / "captures.json").read_text())
    ticket = folder / "captures.json"
    cap = json.loads(ticket.read_text())
    require(cap["base"] == BASE and cap["revisions"] == REVISIONS | EXTRA, "revisions")
    require(cap["inputs"] == base["inputs"] and cap["inputs"][CODE.name] == digest(CODE), "inputs")
    require(set(cap["results"]) == set(map(str, EXTENDED)), "extended inventory")
    old = original / "captures.json"
    prior = json.loads(old.read_text())
    data, check = archive_data(archive), native(archive)
    models, sources, poses, matches, records = {}, {}, {}, {}, {}
    largest = 0
    for mask in EXTENDED:
        ref = mask & 31
        item = cap["results"][str(mask)]
        require(len(item["records"]) == 4 and len(item["files"]) == 9, "inventory")
        for src, h in item["files"].items():
            if src in base["results"][str(ref)]["files"]:
                require(h == base["results"][str(ref)]["files"][src], "primary source")
            else:
                bits = {
                    "ExponentialMap.java": 32,
                    "RotationDerivatives.java": 64,
                    "ShapeVolume.java": 384,
                }
                name = Path(src).name
                require(name in bits, "additional source")
                require(
                    sources.setdefault(name, {}).setdefault(mask & bits[name], h) == h,
                    "changed source",
                )
        for steps in (0, 12):
            key = f"{mask}-{steps}"
            src = folder / (key + "-ea.jsonl")
            h = digest(src)
            require(
                h
                == digest(folder / (key + "-da.jsonl"))
                == item["records"][key + "-ea"]
                == item["records"][key + "-da"],
                "assertions",
            )
            records[key] = h
            if mask == ref:
                require(
                    h == base["results"][str(ref)]["records"][key + "-ea"],
                    "changed primary observation",
                )
            build = "nitrogen" if ref == 31 else "combined"
            previous = f"{build}-detached-cif--1-IDOSCORE-{steps}-ea-1"
            expected = prior["records"][previous]
            require(expected == digest(original / (previous + ".jsonl")), "prior digest")
            if h == expected:
                matches.setdefault(f"{ref}-{steps}", []).append(mask)
            if mask >= 510:
                require(h == expected, "extended replication")
            poses[key], largest = assess(src, mask, steps, data, check, models, largest)
    require(
        len(sources) == 3
        and all(
            len(set(v.values())) == len(v) == (4 if k == "ShapeVolume.java" else 2)
            for k, v in sources.items()
        ),
        "source combinations",
    )
    effects = {}
    for i, name in enumerate(EXTRA, 5):
        bit = 1 << i
        effects[name] = [
            f"{m}-{s}"
            for m in EXTENDED
            if not m & bit
            for s in (0, 12)
            if records[f"{m}-{s}"] != records[f"{m+bit}-{s}"]
        ]
    return dict(
        first=initial["manifest"],
        priorFailures=initial["priorFailures"],
        original=digest(old),
        manifest=digest(ticket),
        comparison=digest(Path(__file__)),
        reader=initial["comparison"],
        extra=EXTRA,
        sources=sources,
        maxError=largest,
        exact=matches,
        changed=effects,
        poses=poses,
        records=records,
    )


if __name__ == "__main__":
    print(
        json.dumps(extension(*map(Path, sys.argv[1:])), indent=2, sort_keys=True, allow_nan=False)
    )
