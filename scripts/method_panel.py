"""Pair all public call references to execution during their attributed test or protocol."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import argparse
import os

from common import Path, local, pilot, jar, read, loads, require, sha, run, write
import dispatch
import method_windows as windows
import receivers
from metrics import jacoco
from protocol_hits import measure

PROTOCOLS = ("Runner.main", "StateTrace.main")
TEST_SOURCE = pilot / "src/test/java"


def select():
    target = {}
    with (local/"api-scope.jsonl").open() as source:
        for line in source:
            row = loads(line)
            if row.get("calls") and row.get("entered"):
                key = row["id"]
                require(key not in target and len(row["calls"]) == len(set(row["calls"])), "duplicates")
                target[key] = row
    return target


def partition(wanted):
    # Group by test class. Keep exact exception frames in their own JVM.
    batches = defaultdict(set)
    sources = {}
    for name, signature in wanted:
        if name in PROTOCOLS:
            continue
        cls = name.split(".")[0]
        if cls not in sources:
            sources[cls] = (TEST_SOURCE/(cls + ".java")).read_text()
        index = 6 if "getStackTrace(" in sources[cls] else (ord(cls[0]) - 65) % 6
        batches[index].add((name,signature))
    return batches, {name for name, text in sources.items()
                     if any(s in text for s in ("ChildJvm.", "ProcessBuilder", "getProtectionDomain("))}


def batch(tmp, cp, number, targets):
    work = tmp / str(number)
    work.mkdir()
    results = []
    forks = []
    for order in ["forward", "reverse"]:
        observed = windows.launch(work, cp, targets, jar, order, children=True, traced=number==6)
        names = read(work/(order + ".children"))
        require(set(names) <= set(observed) and len(names) == len(set(names)), "unexpected child")
        forks.append(set(names))
        results.append(observed)
    return results, forks


def integrate(targets, batches, by_batch, programs):
    require(set(batches) == set(by_batch), "wrong group set")
    require(set(programs) == set(PROTOCOLS), "protocol set")
    orders = [{}, {}]
    forks = set()
    changed_order = []
    changed_forks = set()
    for number, expected in batches.items():
        data, names = by_batch[number]
        require(len(data) == len(names) == 2, "order count")
        require(all(group <= set(hits) for group,hits in zip(names, data)), "child without test")
        forks.update(names[0] | names[1])
        changed_forks.update(names[0] ^ names[1])
        if list(data[0]) != list(data[1]):
            changed_order.append(number)
        for result, captured in zip(orders, data):
            require(set(captured) == {n for n,_ in expected}, "missing JUnit test")
            require(not set(captured).intersection(result), "test ran in two groups")
            result.update(captured)
    for name in PROTOCOLS:
        require(len(programs[name]) == 2 and programs[name][0] == programs[name][1], "protocol replay")
        for result, hits in zip(orders, programs[name]):
            result[name] = hits
    summary = windows.observe(targets, orders)
    summary["differentForks"] = sorted(changed_forks)
    summary["forks"] = sorted(forks)
    summary["changedOrder"] = sorted(changed_order)
    return summary


def measure_all(targets, jobs, probe=windows.PROBE):
    wanted = windows.pairs(targets)
    groups, external = partition(wanted)
    agent = jacoco("agent","runtime","47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b")
    cli = jacoco("cli","nodeps","8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3")
    with TemporaryDirectory() as work:
        tmp = Path(work)
        cp, tests = receivers.compile_tests(TEST_SOURCE, tmp)
        cp = os.pathsep.join([cp, str(tests), str(cli), str(agent)])
        run("javac", "-encoding", "UTF-8", "-proc:none", "-cp", cp, "-d", tmp, probe, timeout=30)
        with ThreadPoolExecutor(jobs) as pool:
            futures = {i:pool.submit(batch,tmp,cp,i,groups[i]) for i in sorted(groups)}
            results = {i:f.result() for i,f in futures.items()}
        programs = {}
        for name in PROTOCOLS:
            keys = {k for n,k in wanted if n == name}
            programs[name] = [measure(name.split(".")[0],keys) for _ in range(2)]
        summary = integrate(targets, groups, results, programs)
        # Restrict the optional marker run to tests that do not depend on class location.
        extra = []
        deferred = []
        for i,group in groups.items():
            applicable = []
            for name, key in summary["missing"]:
                if (name,key) in group:
                    if name in summary["forks"] or name.split(".")[0] in external:
                        deferred.append((name,key))
                    else:
                        applicable.append((name,key))
            if applicable:
                marked = windows.launch(tmp/str(i), cp, applicable, jar, "entry",
                                        direct=True, traced=i==6)
                require(set(marked)=={n for n,_ in applicable}, "diagnostic test missing")
                extra.extend((name,key) for name,key in applicable if key in marked[name])
        summary["marker"] = sorted(extra)
        summary["deferred"] = sorted(deferred)
        return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, choices=(1,2), default=1)
    args = parser.parse_args()
    receipt = dispatch.inputs()[-1]
    report = measure_all(select(), args.jobs)
    report.update(binding=receipt["binding"], probe=sha(windows.PROBE),
                  scope=sha(local / "api-scope.jsonl"))
    write(local / "method-panel.json", report)
    print({k:v if isinstance(v,int) else len(v) for k,v in report.items()})
