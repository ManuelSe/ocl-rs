"""Retain original and revised carbonyl references and compare all captures."""

from collections import Counter
from contextlib import ExitStack
from pathlib import Path
import json
import sys

import rdkit
from ccd import sha, require
import carbonyl_reference
import carbonyl_panel
import pubchem_graph

BUILDS = ("pin", "current26", "master", "combined", "fixed", "union85")


def tally(files):
    totals = Counter()
    shifts = Counter()
    sites = Counter()
    last = 0
    for index, row in enumerate(zip(*files, strict=True), 1):
        original, linear, strict, recursive, *java = row
        cid, expected = json.loads(strict)
        require(
            int(cid) > last and strict == recursive, "selection order or independent disagreement"
        )
        last = int(cid)
        expected_map = dict(expected)
        require(
            expected == [list(pair) for pair in sorted(expected_map.items())],
            "sorted unique groups",
        )
        require(
            all(
                type(k) is int and 0x280 <= k <= 0x29F and type(v) is int and v > 0
                for k, v in expected
            ),
            "counts",
        )
        sites.update(expected_map)
        totals["records"] += 1
        totals["positives"] += bool(expected)
        totals["originalDisagreements"] += original != linear
        for name, line in (("walk", original), ("linear", linear)):
            key, values = json.loads(line)
            require(key == cid, "reference ID")
            if values != expected:
                totals[name] += 1
                if name == "linear":
                    require(
                        key == "435345"
                        and values == [[660, 2], [662, 1]]
                        and expected == [[656, 2], [662, 1]],
                        "ring",
                    )
                else:
                    old, new = Counter(dict(values)), Counter(expected_map)
                    before, after = old - new, new - old
                    require(
                        set(before) <= {656, 664}
                        and after == {k + 4: v for k, v in before.items()},
                        "unexpected shift",
                    )
                    shifts.update(before)
        for b, line in zip(("pin", "fixed"), java, strict=True):
            key, forward, reverse = line.rstrip("\n").split("\t")
            require(key == cid and forward == reverse, "Java order")
            actual = json.loads(forward)
            totals[b + "Disagreements"] += actual != expected
            require(
                actual == (expected if b == "fixed" else json.loads(original)[1]), "observations"
            )
    require(totals["records"] == 252590 and totals["positives"] == 132983, "inventory")
    require(
        totals["linear"] == 1 and totals["originalDisagreements"] == 739 and totals["walk"] == 738,
        "initial checks",
    )
    require(shifts == {656: 769, 664: 1}, "classification counts")
    return dict(totals=totals, changes=shifts, sites=sites)


def compare(folder, probe, jars):
    inputs = {}
    for i in (1, 2):
        base = folder / f"complete{i}"
        data = json.loads((base / "manifest.json").read_bytes())
        for role, file in [
            ("selected", "data"),
            ("expected", "expected"),
            ("original", "original"),
        ]:
            require(sha(base / (file + ".jsonl")) == data[role], "selection file")
        require(data["selector"] == sha(Path(carbonyl_panel.__file__)), "selector")
        for k in ("linear", "recursive"):
            data[k] = sha(base / (k + ".jsonl"))
        if i == 1:
            inputs = data
        else:
            require(inputs == data, "second selection")
    builds = dict(zip(BUILDS, map(sha, jars), strict=True))
    captures = {}
    for b in BUILDS:
        captures[b] = sha(folder / f"{b}-ea.tsv")
        require(captures[b] == sha(folder / f"{b}-da.tsv"), "assertion effects")
        require(
            captures[b] == captures["fixed" if b in ("fixed", "union85") else "pin"],
            "cross-build agreement",
        )
    with ExitStack() as stack:
        files = [
            stack.enter_context((base / (k + ".jsonl")).open())
            for k in ("original", "linear", "expected", "recursive")
        ]
        files.extend(stack.enter_context((folder / f"{b}-ea.tsv").open()) for b in ("pin", "fixed"))
        result = tally(files)
    require({str(k): v for k, v in result["sites"].items()} == inputs["leaves"], "leaf inventory")
    tools = {
        p.name: sha(p)
        for p in map(Path, [probe, __file__, carbonyl_reference.__file__, pubchem_graph.__file__])
    }
    return dict(
        inputs=inputs,
        builds=builds,
        captures=captures,
        rdkit=rdkit.__version__,
        tools=tools,
        **result,
    )


if __name__ == "__main__":
    root, probe, *jars = map(Path, sys.argv[1:])
    print(json.dumps(compare(root, probe, jars), indent=2, sort_keys=True))
