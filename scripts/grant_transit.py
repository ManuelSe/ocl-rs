"""Compare native-code transport observations against mapped tetrahedral expectations."""

from collections import Counter
import json
from pathlib import Path
import sys

import grant_compare
import grant_union
from grant_stereo import require, sha

ROOT = Path(__file__).resolve().parents[1]
STAGES = (
    "parse",
    "canonicalSource",
    "canonical",
    "retainedSource",
    "retained",
    "mapsSource",
    "maps",
    "invented",
)


def check(stream, expectations, errors):
    total = 0
    counts = Counter()
    for text, case in zip(stream, expectations, strict=True):
        key, *values = text.rstrip("\n").split("\t")
        ref = json.loads(case)
        require(key == str(ref["row"]) and len(values) == 2 * len(STAGES), "stage or order")
        for i, value in enumerate(values):
            stage = STAGES[i // 2]
            side = ("reactants", "products")[i % 2]
            if value.startswith("!"):
                issues = [(value, 0)]
            else:
                issues = grant_compare.check_role(value, ref, i % 2)
            for outcome, site in issues:
                counts[f"{stage}/{side}/{outcome}"] += 1
                if outcome != "match":
                    print(key, stage, side, outcome, site, sep="\t", file=errors)
        total += 1
    return total, counts


def analyze(root, out, jars):
    builds = dict(zip(("pin", "master", "combined"), map(sha, jars), strict=True))
    require(
        builds == json.loads((ROOT / "reports/grant-rings.json").read_text())["builds"], "builds"
    )
    out.mkdir(parents=True)
    meta = json.loads((root / "data/manifest.json").read_text())
    for part in ("data", "repeat"):
        for file, k in (("inputs.tsv", "inputs"), ("expected.jsonl", "expectations")):
            require(sha(root / part / file) == meta[k], "selection")
        require(json.loads((root / part / "manifest.json").read_text()) == meta, "metadata")
    require(meta["records"] == 32542 and meta["sites"] == 49270 and meta["shared"] == 5640, "cases")
    require(sha(Path(grant_union.__file__)) == meta["selector"], "selector")
    results = {}
    success = True
    for b in ("pin", "master", "combined"):
        raw = root / f"out/{b}-ea.tsv"
        digest = sha(raw)
        require(sha(root / f"out/{b}-da.tsv") == digest, "assertion replay")
        report = out / f"{b}-failures.tsv"
        with raw.open() as source, (root / "data/expected.jsonl").open() as expected, report.open(
            "x"
        ) as errors:
            total, counts = check(source, expected, errors)
        require(total == meta["records"] and sha(raw) == digest, "capture")
        success &= counts == {
            f"{stage}/{role}/match": meta["sites"]
            for stage in STAGES
            for role in ("reactants", "products")
        }
        results[b] = dict(observations=digest, counts=counts, errors=sha(report))
    return success, dict(
        builds=builds,
        selection=meta,
        probe=sha(ROOT / "validation/differential/GrantTransit.java"),
        reader=sha(Path(grant_compare.__file__)),
        checker=sha(Path(__file__)),
        results=results,
    )


if __name__ == "__main__":
    success, report = analyze(Path(sys.argv[1]), Path(sys.argv[2]), list(map(Path, sys.argv[3:])))
    print(json.dumps(report, sort_keys=True, indent=2))
    sys.exit(int(not success))
