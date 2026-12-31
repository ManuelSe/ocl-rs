"""Check raw OCL bond parities using the selected external map pairs."""

from collections import Counter
from pathlib import Path
import json, sys
from ccd import sha, require

STAGES = ("parse", "smiles", "all", "maps", "invent")
ROLES = ("reactants", "products")
ORDERS = ("original", "flipped")


def decode(field):
    result = {}
    if field.startswith("!"):
        return result
    for item in field.split(";") if field else []:
        x, y, a, b, c, d, p = map(int, item.split(":"))
        require(0 < x < y and (x, y) not in result, "endpoints")
        result[x, y] = (a, b, c, d, p)
    return result


def verdict(value, ends, expected):
    require(expected in (1, 2), "expectation")
    if value is None:
        return "missing"
    a, b, c, d, p = value
    if [sorted([a, b]), sorted([c, d])] != ends:
        return "substituents"
    if p not in (1, 2):
        return "unspecified"
    # OCL references the lower atom index at each end. H is listed last.
    observed = 3 - p if (a < b) ^ (c < d) else p
    return "matched" if observed == expected else "inverted"


def compare(selection, captures, probe):
    meta = json.loads((selection / "manifest.json").read_text())
    for key, name in (("inputs", "inputs.tsv"), ("sites", "sites.jsonl")):
        require(meta[key] == sha(selection / name), key)
    expected = list(map(json.loads, (selection / "sites.jsonl").read_text().splitlines()))
    inputs = (selection / "inputs.tsv").read_text().splitlines()
    ids = [int(line.split("\t")[0]) for line in inputs]
    require(
        ids == [row["row"] for row in expected] == sorted(set(ids))
        and len(ids) == meta["counts"]["selected"],
        "rows",
    )
    require(sum(len(row["sites"]) for row in expected) == sum(meta["types"].values()), "sites")
    reports = {}
    baseline = {}
    for build in ["pin", "master", "combined"]:
        paths = [captures / f"{build}-{flag}.tsv" for flag in ["ea", "da"]]
        require(sha(paths[0]) == sha(paths[1]), "assertion modes")
        counts = Counter()
        diffs = Counter()
        failures = []
        for raw, row in zip(paths[0].read_text().splitlines(), expected, strict=True):
            i, *fields = raw.split("\t")
            require(int(i) == row["row"] and len(fields) == 20, "record")
            for index, field in enumerate(fields):
                stage = STAGES[(index // 2) % 5]
                side = index % 2
                condition = ORDERS[index // 10] + "-" + stage + "-" + ROLES[side]
                got = decode(field)
                key = (i, index)
                prior = baseline.setdefault(key, got)
                targets = set()
                for pair, ends, left, right in row["sites"]:
                    pair = tuple(pair)
                    require(pair not in targets, "duplicate site")
                    targets.add(pair)
                    v = got.get(pair)
                    state = verdict(v, ends, (left, right)[side])
                    counts[state] += 1
                    if state != "matched":
                        failures.append(
                            [i, list(pair), condition, state, field if field.startswith("!") else v]
                        )
                    if v != prior.get(pair):
                        diffs[condition] += 1
                require(
                    {k: v for k, v in prior.items() if k not in targets}
                    == {k: v for k, v in got.items() if k not in targets},
                    "unselected observation changed",
                )
        reports[build] = dict(
            digest=sha(paths[0]), counts=counts, differencesFromPin=diffs, failures=failures
        )
    return dict(selection=meta, probe=sha(probe), comparison=sha(Path(__file__)), reports=reports)


if __name__ == "__main__":
    print(json.dumps(compare(*map(Path, sys.argv[1:])), indent=2, sort_keys=True))
