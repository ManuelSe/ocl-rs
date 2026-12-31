"""Compare committed Java evidence. This readout cannot open the Rust gate."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import scope
from common import require


def digest(data):
    return hashlib.sha256(data).hexdigest()


def snapshot(ref):
    def git(*args):
        return subprocess.check_output(["git", *args])

    rev = git("rev-parse", "--verify", "--end-of-options", ref + "^{commit}").decode().strip()

    def fetch(path):
        return git("cat-file", "blob", rev + ":" + path)

    return dict(commit=rev, **summarize(fetch, digest(Path(scope.__file__).read_bytes())))


def summarize(fetch, classifier):
    def load(path):
        return json.loads(fetch(path))

    report = load("reports/scope.json")
    index = load("validation/review-inputs.json")
    require(index["pin"] == report["pin"] == load("upstream/upstream.lock")["sha"], "different pin")
    require(
        report["classification"] == classifier == digest(fetch("scripts/scope.py")),
        "different classification",
    )
    for field, path in (
        ("inventory", "inventory/generated.json"),
        ("tests", "inventory/test-api.json"),
    ):
        require(
            report[field] == digest(fetch(path)) == index["files"]["inventory"][path],
            "stale " + path,
        )
    inventory = load("inventory/generated.json")["summary"]
    mapping = load("inventory/test-api.json")
    drivers = {"Runner.main", "StateTrace.main"}
    require(drivers <= mapping.keys(), "missing drivers")
    mutants = Counter()
    for name, field in (("domain", "mutated"), ("graph", "source")):
        panel = load("reports/" + name + "-mutations.json")
        require(panel["jar"] == report["jar"], "different mutant jar")
        rows = panel["killed"]
        require(
            rows and len(set(x[field] for x in rows)) == len(rows), "duplicate or missing mutants"
        )
        for row in rows:
            if name == "graph":
                require(row["caught"] and row["case"], "missing graph witness")
                mutants["graph"] += 1
            else:
                owner = row["owner"]
                require(row["test"] and row["assertion"], "missing domain witness")
                mutants[
                    scope.domain(owner if "." in owner else scope.chem + owner.replace("/", "."))
                ] += 1
    groups = report["groups"]
    require(mutants.keys() <= groups.keys(), "unknown domain")
    require(
        sum(v["declarations"] for v in groups.values()) == inventory["public"],
        "incomplete inventory",
    )
    domains = {}
    for k, v in groups.items():
        require(all(type(x) is int and x >= 0 for x in v.values()), "invalid counts")
        require(
            v["both"] <= min(v["explicit"], v["entered"])
            and v["explicit"] + v["entered"] - v["both"] <= v["public"] <= v["declarations"],
            "inconsistent intersection",
        )
        for field in ("line", "branch"):
            require(v[field] <= v[field + "Total"], "invalid counter")
        domains[k] = dict(**v, mutants=mutants[k], missing=v["public"] - v["both"])
    totals = {
        k: sum(x[k] for x in domains.values())
        for k in ("public", "entered", "explicit", "both", "line", "branch", "mutants", "missing")
    }
    reach = load("reports/reach.json")
    require(
        reach["pin"] == report["pin"]
        and reach["jar"] == report["jar"]
        and reach["totals"] == {k: totals[k] for k in ("public", "entered", "explicit", "both")},
        "reach mismatch",
    )
    components = report["components"]
    n = components["total"]
    overlap = components["allCalledAndEntered"]
    require(
        n == inventory["components"]
        and len(overlap) == len({v["component"] for v in overlap})
        and all(len(overlap) <= components[k] <= n for k in ("withCalls", "withEntries")),
        "invalid component counts",
    )
    totals.update(
        mappedTests=len(mapping) - len(drivers),
        groupsReached=components["withEntries"],
        groupsWithFullOverlap=len(overlap),
        componentsComplete=inventory["complete"],
    )
    return dict(pin=report["pin"], jar=report["jar"], totals=totals, domains=domains)


def compare(left, right):
    require(
        left["pin"] == right["pin"] and left["jar"] == right["jar"], "different reference build"
    )
    require(left["domains"].keys() == right["domains"].keys(), "different domains")
    for name, row in right["domains"].items():
        for field in ("public", "declarations", "lineTotal", "branchTotal"):
            require(row[field] == left["domains"][name][field], "changed denominator")

    def diff(a, b):
        return {k: v - a[k] for k, v in b.items()}

    return dict(
        totals=diff(left["totals"], right["totals"]),
        domains={k: diff(left["domains"][k], v) for k, v in right["domains"].items()},
    )


def table(left, right):
    changes = compare(left, right)
    print("Java evidence from", left["commit"][:10], "to", right["commit"][:10])
    for k, label in [
        ("mappedTests", "Mapped JUnit methods"),
        ("mutants", "Mutants caught"),
        ("entered", "Signatures reached"),
        ("both", "Explicitly called and reached"),
        ("groupsReached", "Groups reached"),
        ("groupsWithFullOverlap", "Groups with all signatures called and reached"),
        ("componentsComplete", "Components marked complete"),
    ]:
        print(
            f'{label:47} {left["totals"][k]:>7,} → {right["totals"][k]:>7,}  ({changes["totals"][k]:+,})'
        )
    print("\nDomain          Entered    Both   Lines Branches Mutants  Gap now")
    for k, row in sorted(changes["domains"].items()):
        print(
            f"{k:15}"
            + "".join(f"{row[f]:+8,}" for f in ("entered", "both", "line", "branch", "mutants"))
            + f'{right["domains"][k]["missing"]:9,}'
        )
    print(
        "Gap counts signatures missing a direct call or an entry. Counts do not imply scientific approval."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before")
    parser.add_argument("after", nargs="?", default="HEAD")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    a, b = map(snapshot, (args.before, args.after))
    if args.json:
        print(json.dumps(dict(before=a, after=b, change=compare(a, b)), indent=2, sort_keys=True))
    else:
        table(a, b)
