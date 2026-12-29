"""Compare attributed calls to method entries during the same JUnit test."""

import argparse
import os
from shutil import copytree
import dispatch
from tempfile import TemporaryDirectory
from common import Path, drawing_flags, jar, local, pilot, read, require, run, sha, write, loads
from metrics import jacoco
import receivers

PROBE = Path("validation/differential/MethodWindows.java")


def select():
    groups = {g["component"]:g["signatures"] for g in read(local / "scope.json")
              ["components"]["allCalledAndEntered"] if g["dependencies"] == 0}
    targets = {}
    with (local / "api-scope.jsonl").open() as source:
        for raw in source:
            row = loads(raw)
            if row["component"] in groups and row.get("declaringType") == "publicChain" and "calls" in row:
                require(row["entered"] and row["calls"] and row["id"] not in targets, "scope")
                targets[row["id"]] = row
                groups[row["component"]] -= 1
    require(groups and not any(groups.values()), str({k:v for k,v in groups.items() if v}))
    return targets


def pairs(targets):
    return {(test, key) for key, row in targets.items() for test in row["calls"]}


def observe(targets, orders):
    wanted = pairs(targets)
    require(wanted and len(orders) == 2, "missing observations")
    tests = {test for test, _ in wanted}
    by_test = {name:set() for name in tests}
    for test, key in wanted:
        by_test[test].add(key.split("#")[0])
    for capture in orders:
        require(set(capture) == tests, "wrong tests")
        for name, methods in capture.items():
            require(isinstance(methods, list) and methods == sorted(set(methods)), "bad method list")
            owners = by_test[name]
            require(all("#" in k and k.split("#")[0] in owners for k in methods), "wrong owner")
    stable = {(name, key) for name, key in wanted if all(key in c[name] for c in orders)}
    different = {(n, k) for n, k in wanted if (k in orders[0][n]) != (k in orders[1][n])}
    return dict(tests=len(tests), pairs=len(wanted), matching=len(stable),
                signatures=len(targets), withMatch=len({k for _, k in stable}),
                testsWithMatch=len({n for n, _ in stable}),
                groups=len({row["component"] for row in targets.values()}),
                different=sorted(different), missing=sorted(wanted-stable),
                matches={k:sorted(n for n in targets[k]["calls"] if (n, k) in stable)
                         for k in targets})


def launch(tmp, cp, targets, library, order, *, direct=False, children=False, traced=False):
    plan = tmp / "plan"
    rows = {(name, key.split("#")[0]) for name, key in targets}
    plan.write_text("".join(f"{test}\t{owner}\n" for test, owner in sorted(rows)))
    destination = tmp / order
    option = []
    if direct:
        classes = tmp / ("copies-" + order)
        classes.mkdir()
        cp = str(classes) + os.pathsep + cp
        option = [classes]
        flags = []
    else:
        agent = jacoco("agent", "runtime", "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b")
        owners = ":".join(sorted({owner for _, owner in rows}))
        if children:
            dest = tmp / (order + ".exec")
            flags = [f"-Docl.test.coverage.file={dest}", f"-javaagent:{agent}=destfile={dest},includes={owners}"]
        else:
            flags = [f"-javaagent:{agent}=output=none,includes={owners}"]
    if traced:
        flags.append("-XX:-OmitStackTraceInFastThrow")
    run("java", "-ea", "-Xmx1g", "-XX:ActiveProcessorCount=2", *drawing_flags,
        "-Dfile.encoding=UTF-8", *flags, "-cp", cp, "MethodWindows", plan,
        library.absolute(), destination, order, *option, cwd=pilot, timeout=450)
    return read(destination)


def diagnose(tmp, cp, missing, library, mode):
    if not missing:
        return []
    observations = launch(tmp, cp, missing, library, mode, direct=True)
    require(set(observations) == {n for n, _ in missing}, "missing diagnostic test")
    return [(n, k) for n, k in missing if k in observations[n]]


def capture(targets, comparison=None):
    agent = jacoco("agent", "runtime", "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b")
    cli = jacoco("cli", "nodeps", "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3")
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        cp, tests = receivers.compile_tests(pilot / "src/test/java", tmp)
        cp = os.pathsep.join([cp, str(tests), str(cli), str(agent)])
        run("javac", "-proc:none", "-cp", cp, "-d", tmp, PROBE, timeout=30)
        orders = [launch(tmp, cp, pairs(targets), jar, order) for order in ["forward", "reverse"]]
        report = observe(targets, orders)
        report["ordersDiffer"] = list(orders[0]) != list(orders[1])
        missing = report["missing"]
        report["diagnostic"] = diagnose(tmp, cp, missing, jar, "direct")
        if comparison and missing:
            patch = Path("validation/deviations/expectations.patch").resolve()
            source = tmp / "src"
            copytree(pilot / "src/test/java", source)
            run("git", "apply", "--no-index", patch, cwd=source)
            dependencies = cp.split(os.pathsep)
            require(Path(dependencies[2]).resolve() == jar.resolve(), "reference classpath")
            dependencies[2] = str(comparison.resolve())
            changed = tmp / "changed"
            changed.mkdir()
            candidate = os.pathsep.join([str(changed), *dependencies])
            files = {source / (name.split(".")[0] + ".java") for name, _ in missing}
            run("javac", "-proc:none", "-cp", candidate, "-d", changed, *sorted(files), timeout=60)
            report["comparison"] = dict(jar=sha(comparison), patch=sha(patch),
                observed=diagnose(tmp, candidate, missing, comparison, "comparison"))
        return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--comparison", type=Path)
    args = parser.parse_args()
    receipt = dispatch.inputs()[-1]
    require(receipt["outputs"]["scope.json"] == sha(local / "scope.json"), "stale scope")
    report = capture(select(), args.comparison)
    report.update(binding=receipt["binding"], probe=sha(PROBE), scope=sha(local / "api-scope.jsonl"))
    write(local / "method-windows.json", report)
    print({k:v for k,v in report.items() if isinstance(v, (bool, int))})
