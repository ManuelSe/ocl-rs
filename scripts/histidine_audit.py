"""Cross-check every captured 3HS4 pose after changes to histidine preparation."""

from pathlib import Path
from itertools import product
import json
import math
import sys

import zinc_audit as audit
from histidine_capture import require, digest, label


def compare(archive, original, pair, report):
    native = audit.native(archive)
    result = json.loads(report.read_text())
    largest = 0
    total = 0
    for root, builds, key in [
        (original, ["pin", "combined", "nitrogen"], "manifest"),
        (pair, ["parent", "fixed"], "pair"),
    ]:
        receipt = root / "captures.json"
        require(digest(receipt) == result[key], "capture manifest")
        records = json.loads(receipt.read_text())["records"]
        for build, prep, frame, charge, score, iterations, mode in product(
            builds,
            ["detached", "isolated", "neutral"],
            ["pdb", "cif"],
            [0, -1],
            ["IDOSCORE", "CHEMPLP"],
            [0, 12],
            ["ea", "da"],
        ):
            name = label((build, prep, frame, charge, score, iterations))
            key = name + "-" + mode + "-1"
            path = root / (key + ".jsonl")
            require(digest(path) == records[key], "raw capture")
            rows = path.read_text().splitlines()
            require(len(rows) == 9 and json.loads(rows[-1]) == ["done", 4], "incomplete")
            for line, expected in zip(rows[4:8], result["cases"][name], strict=True):
                kind, value, parts, geometry = json.loads(line)
                require(
                    kind == "pose" and value == expected["score"] and parts == expected["terms"],
                    "score",
                )
                measures = audit.measure(geometry, charge, frame, native)
                for observed, metric in zip(
                    measures, ["rmsd", "wrong", "distance", "error"], strict=True
                ):
                    delta = float(abs(observed - expected[metric]))
                    require(math.isfinite(delta) and delta <= 1e-12, metric)
                    largest = max(delta, largest)
                total += 1
    require(total == 1920, "pose count")
    return dict(
        poses=total,
        largest=largest,
        report=digest(report),
        code=digest(Path(__file__)),
        audit=digest(Path(audit.__file__)),
        rdkit=audit.rdkit.__version__,
        gemmi=audit.gemmi.__version__,
        numpy=audit.np.__version__,
    )


if __name__ == "__main__":
    print(json.dumps(compare(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
