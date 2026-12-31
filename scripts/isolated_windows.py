"""Replay deferred and order-sensitive test windows in dedicated JVMs."""

from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys

from common import local, jar, read, require, sha, run, write
import dispatch
import method_panel as panel
import method_windows as windows
from metrics import jacoco
import receivers


def select(report, wanted):
    by_test = defaultdict(set)
    missing = set(map(tuple, report["missing"]))
    require(missing <= wanted, "unknown pair")
    for group in ("different", "deferred"):
        entries = list(map(tuple, report[group]))
        require(
            len(entries) == len(set(entries)) and set(entries) <= missing, "inconsistent " + group
        )
        for test, key in entries:
            require(test not in panel.PROTOCOLS, "protocol")
            by_test[test].add(key)
    require(by_test, "no window")
    return by_test


def summarize(selected, attempts):
    require(len(attempts) == 2 and all(set(a) == set(selected) for a in attempts), "missing run")
    hits = []
    absent = []
    forked = []
    for test, keys in sorted(selected.items()):
        observations = []
        for a in attempts:
            found, child = a[test]
            require(found <= keys and type(child) is bool, "unplanned")
            observations.append((found, child))
        require(observations[0] == observations[1], "inconsistent " + test)
        found, child = observations[0]
        if child:
            forked.append(test)
        for key in sorted(keys):
            (hits if key in found else absent).append((test, key))
    return dict(tests=len(selected), captured=forked, matched=hits, unseen=absent)


def measure(source):
    report = read(source)
    receipt = dispatch.inputs()[-1]
    require(
        report["binding"] == receipt["binding"]
        and report["probe"] == sha(windows.PROBE)
        and report["scope"] == sha(local / "api-scope.jsonl"),
        "panel binding",
    )
    selected = select(report, windows.pairs(panel.select()))
    groups, _ = panel.partition({(t, k) for t, keys in selected.items() for k in keys})
    traced = {t for t, k in groups.get(6, set())}
    agent = jacoco(
        "agent", "runtime", "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b"
    )
    cli = jacoco(
        "cli", "nodeps", "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3"
    )
    result = []
    with TemporaryDirectory() as work:
        tmp = Path(work)
        cp, tests = receivers.compile_tests(panel.TEST_SOURCE, tmp)
        cp = os.pathsep.join([cp, str(tests), str(cli), str(agent)])
        run(
            "javac",
            "-encoding",
            "UTF-8",
            "-proc:none",
            "-cp",
            cp,
            "-d",
            tmp,
            windows.PROBE,
            timeout=30,
        )
        for n in range(2):
            one = {}
            for i, test in enumerate(sorted(selected, reverse=bool(n))):
                print(n, i, test, flush=True)
                dest = tmp / f"t{n}-{i}"
                dest.mkdir()
                keys = selected[test]
                data = windows.launch(
                    dest,
                    cp,
                    {(test, k) for k in keys},
                    jar,
                    "forward",
                    children=True,
                    traced=test in traced,
                )
                children = read(dest / "forward.children")
                require(set(data) == {test} and children in ([], [test]), "unexpected window")
                one[test] = keys.intersection(data[test]), bool(children)
            result.append(one)
    require(read(source) == report and dispatch.inputs()[-1] == receipt, "input changed")
    return dict(**summarize(selected, result), panel=sha(source), checker=sha(Path(__file__)))


if __name__ == "__main__":
    out = measure(Path(sys.argv[1]) if len(sys.argv) > 1 else local / "method-panel.json")
    write(local / "isolated-windows.json", out)
    print({k: len(v) if type(v) == list else v for k, v in out.items()})
