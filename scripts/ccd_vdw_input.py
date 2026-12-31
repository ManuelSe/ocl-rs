"""Select exactly the bound acyclic CCD study."""

import json
from pathlib import Path
import sys

from ccd_mmff import ROOT, digest, require, eligible


def rows(path):
    binding = json.loads((ROOT / "reports/ccd.json").read_text())["inputs"]["reference.jsonl"]
    require(digest(path) == binding, "development digest")
    seen = set()
    with path.open() as stream:
        for row in map(json.loads, stream):
            if eligible(row):
                require(row["id"] not in seen, "duplicate")
                seen.add(row["id"])
                yield row
    require(len(seen) == 1802, "development records")


if __name__ == "__main__":
    for row in rows(Path(sys.argv[1])):
        print(
            row["id"],
            len(row["atoms"]),
            *(v for z, m, q, *xyz in row["atoms"] for v in [z, *xyz]),
            *(v for b in row["bonds"] for v in b)
        )
