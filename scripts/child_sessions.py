"""Pair compiler-resolved child entry points with execution inside individual JVMs."""

from collections import Counter
from tempfile import TemporaryDirectory
import os
from common import (
    Path,
    drawing_flags,
    jar,
    local,
    loads,
    output,
    pilot,
    read,
    require,
    run,
    sha,
    write,
)
from metrics import jacoco

PROBES = Path("validation/differential")
SOURCE = pilot / "src/test/java"


def summarize(sessions, calls, tests, mapped):
    rows = []
    for row in sessions:
        require(set(row) == {"owner", "test", "hits"}, "session fields")
        owner = row["owner"]
        require(owner in calls and row["test"] in tests, "unknown launch")
        require(
            row["test"].split(".")[0] == owner.split("$")[0], "unexpected test owner"
        )
        hits = row["hits"]
        require(hits == sorted(set(hits)), "unordered coverage")
        rows.append((owner, row["test"], sorted(set(hits) & set(calls[owner]))))
    require(rows, "no launches")
    grouped = {n: set() for n in calls}
    for name, _, hits in rows:
        grouped[name].update(hits)
    paired = set().union(*grouped.values())
    return dict(
        launches=sorted(rows),
        missing=sorted(
            (name, k) for name in calls for k in set(calls[name]) - grouped[name]
        ),
        signatures=len(paired),
        childOnly=sorted(paired - mapped),
    )


def compare(data, calls, tests, mapped):
    require(
        set(data) == {(n, d) for n in (1, 2) for d in ("forward", "reverse")},
        "settings",
    )
    modes = {}
    owners = set()
    for n in (1, 2):
        a, b = (
            summarize(data[n, d], calls, tests, mapped) for d in ("forward", "reverse")
        )

        def counts(summary):
            return Counter((name, tuple(hits)) for name, _, hits in summary["launches"])

        require(counts(a) == counts(b), "program or method drift")
        owners.update(name for name, _, _ in a["launches"])
        modes[str(n)] = dict(forward=a, reverse=b)
    require(owners == set(calls), "missing child entry point")
    return modes


def measure(tmp):
    jacoco(
        "agent",
        "runtime",
        "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b",
    )
    cli = jacoco(
        "cli",
        "nodeps",
        "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3",
    )
    deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    require(Path(deps[0]).resolve() == jar.resolve(), "reference classpath")
    cp = os.pathsep.join(
        [str(tmp), str((pilot / "target/classes").resolve()), *deps, str(cli)]
    )
    run(
        "javac",
        "-proc:none",
        "-encoding",
        "UTF-8",
        "-cp",
        cp,
        "-d",
        tmp,
        PROBES / "ForkCalls.java",
        PROBES / "ForkWindows.java",
        *sorted(SOURCE.rglob("*.java")),
        timeout=90,
    )
    entries = loads(
        output("java", "-cp", cp, "ForkCalls", pilot / "src", jar, timeout=120)
    )
    sources = {p.stem for p in SOURCE.rglob("*.java") if "ChildJvm." in p.read_text()}
    calls = {k: v for k, v in entries.items() if k.split("$")[0] in sources}
    require(sources == {k.split("$")[0] for k in calls}, "unmapped launching class")
    require(
        set().union(*calls.values()) <= read("inventory/generated.json")["api"].keys(),
        "signature",
    )
    tests = read("inventory/test-api.json")
    selected = sorted(name for name in tests if name.split(".")[0] in sources)
    targets = tmp / "targets"
    targets.write_text(
        "\n".join(sorted({k.split("#")[0] for v in calls.values() for k in v}))
    )
    plan, report = tmp / "plan", tmp / "results"
    data = {}
    for n in (1, 2):
        for direction in ("forward", "reverse"):
            plan.write_text(
                "\n".join(selected if direction == "forward" else selected[::-1])
            )
            run(
                "java",
                "-ea",
                "-Xmx1g",
                f"-XX:ActiveProcessorCount={n}",
                *drawing_flags,
                "-cp",
                cp,
                "ForkWindows",
                plan,
                tmp / (str(n) + direction),
                jar.absolute(),
                targets,
                report,
                cwd=pilot,
                timeout=300,
            )
            data[n, direction] = read(report)
    return dict(
        tests=len(selected),
        calls=calls,
        modes=compare(data, calls, selected, set().union(*tests.values())),
        library=sha(jar),
        inventory=sha("inventory/test-api.json"),
    )


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        report = measure(Path(work))
    write(local / "child-sessions.json", report)
    print(report["tests"], len(report["calls"]))
