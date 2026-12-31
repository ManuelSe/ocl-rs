"""Check the redundant V2000 atom parity as a separate source consistency signal."""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys

from pubchem_split import dump, require, sha


def compare(selected, angles):
    inputs = selected / "requests.jsonl"
    keys = selected / "predictions.jsonl"
    observed = angles / "sites.jsonl"
    meta = json.loads((angles / "results.json").read_text())
    require(
        sha(inputs) == meta["selection"]["requests"]
        and sha(keys) == meta["selection"]["predictions"]
        and sha(observed) == meta["sites"],
        "site inputs",
    )
    counts, fields = Counter(), Counter()
    with inputs.open() as source, keys.open() as predictions, observed.open() as data, (
        angles / "parity.tsv"
    ).open("w") as log:
        for a, b, c in zip(source, predictions, data, strict=True):
            item, expected = json.loads(a), json.loads(b)
            cid, rows = json.loads(c)
            require(cid == item["id"] == expected["id"], "record order")
            lines = item["mol"].splitlines()
            require(int(lines[3][12:15]) == 1, "chiral flag")
            for (site, priority, original), (index, h, angular, band, r, w, u) in zip(
                expected["labels"], rows, strict=True
            ):
                require(site == index and original == h and w == u, "site mapping")
                value = int(lines[site + 4][39:42])
                require(value in (1, 2), "atom parity")
                fields[str(value)] += 1
                # In these records any explicit hydrogen already has the highest index.
                for i in priority:
                    if lines[4 + i][31:34].strip() == "H":
                        require(i == max(priority), "explicit hydrogen order")
                        fields["with_hydrogen"] += 1
                swaps = sum(i > j for i, j in combinations(priority, 2))
                parity = "RS"[(value - 1) ^ (swaps % 2)]
                if parity == w:
                    counts["same"] += 1
                else:
                    counts[band + ("/radial" if h == parity else "/angular")] += 1
                    print(cid, index, parity, h, angular, band, r, w, sep="\t", file=log)
    result = dict(
        fields=fields,
        counts=counts,
        comparator=sha(Path(__file__)),
        mismatches=sha(angles / "parity.tsv"),
        sites=sha(observed),
    )
    (angles / "parity.json").write_text(dump(result) + "\n")
    print(fields, counts)


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
