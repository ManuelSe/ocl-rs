"""Compare first-instruction probes on an unchanged method panel."""

from common import Path, read, write, run, require, sha
from method_panel import partition
import method_panel as panel
import method_windows as windows
import receivers, dispatch
from tempfile import TemporaryDirectory
from time import perf_counter
import sys, os


def compare(baseline, old, new):
    report = read(baseline)
    require(report["binding"] == dispatch.inputs()[-1]["binding"], "binding")
    require(report["probe"] in {sha(old), sha(new)}, "baseline probe")
    groups, external = partition(windows.pairs(panel.select()))
    missing = set(map(tuple, report["missing"]))
    deferred = set(map(tuple, report["deferred"]))
    expected = set(map(tuple, report["marker"]))
    agent = panel.jacoco(
        "agent", "runtime", "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b"
    )
    cli = panel.jacoco(
        "cli", "nodeps", "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3"
    )
    trials = {}
    with TemporaryDirectory() as d:
        temp = Path(d)
        cp, tests = receivers.compile_tests(panel.TEST_SOURCE, temp)
        cp = os.pathsep.join([cp, str(tests), str(cli), str(agent)])
        for name, src in [("old", old), ("new", new)]:
            build = temp / name
            build.mkdir()
            run(
                "javac", "-encoding", "UTF-8", "-proc:none", "-cp", cp, "-d", build, src, timeout=40
            )
        found = set()
        for i in sorted(groups):
            targets = (groups[i] & missing) - deferred
            if not targets:
                continue
            require(
                not any(t in report["forks"] or t.split(".")[0] in external for t, k in targets),
                "child process",
            )
            work = temp / str(i)
            work.mkdir()
            previous = None
            rows = []
            for name in ["old", "new"] if i % 2 == 0 else ["new", "old"]:
                start = perf_counter()
                marked = windows.launch(
                    work,
                    str(temp / name) + os.pathsep + cp,
                    targets,
                    jar,
                    name,
                    direct=True,
                    traced=i == 6,
                )
                seconds = perf_counter() - start
                require(set(marked) == {n for n, _ in targets}, "test mismatch")
                current = {(t, k) for t, k in targets if k in marked[t]}
                require(current == expected & targets, "target mismatch")
                complete = {(t, k) for t in marked for k in marked[t]}
                if previous is not None:
                    diff = sorted(previous ^ complete)
                previous = complete
                found.update(current)
                rows.append(
                    dict(
                        version=name,
                        seconds=seconds,
                        testCount=len(marked),
                        allEntries=len(complete),
                        targetHits=len(current),
                    )
                )
                print("result", i, rows[-1], flush=True)
            trials[i] = dict(runs=rows, incidentalDifferences=diff)
    require(found == expected, "missed target")
    require(
        all(not trial["incidentalDifferences"] for trial in trials.values()),
        "incidental entry change",
    )
    return dict(panel=sha(baseline), old=sha(old), new=sha(new), trials=trials)


if __name__ == "__main__":
    write(Path(sys.argv[4]), compare(*map(Path, sys.argv[1:4])))
