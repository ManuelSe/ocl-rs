"""Observe virtual receivers at test call sites without altering the reference build."""

from collections import Counter
import os
from tempfile import TemporaryDirectory

import dispatch
from common import Path, drawing_flags, jar, local, pilot, read, require, run, sha, write

probe = Path("validation/differential/ReceiverProbe.java")


def roots(targets):
    return {test for target in targets.values() for test in target["roots"]}


def analyze(targets, observations):
    selected = roots(targets)
    require(set(observations) == {"tests", "attempts", "returns"}, "invalid capture")
    require(observations["tests"] == sorted(selected), "different selected tests")
    pairs = {}
    for kind in ("attempts", "returns"):
        rows = observations[kind]
        require(isinstance(rows, dict) and rows.keys() <= selected, "unknown test")
        pairs[kind] = set()
        for test, values in rows.items():
            require(values and values == sorted(set(values)), "duplicate or missing event")
            for entry in values:
                target, receiver = entry.split("\t")
                require(target in targets and receiver and "/" not in receiver, "unexpected event")
                pairs[kind].add((test, target, receiver))
    require(pairs["returns"] <= pairs["attempts"], "return without attempt")
    require(pairs["returns"], "no successful call observed")

    lookup = {}
    for key, target in targets.items():
        for candidate in target["candidates"]:
            for receiver in candidate["receivers"]:
                require((key, receiver) not in lookup, "ambiguous implementation")
                lookup[key, receiver] = candidate

    events = []
    for triple in sorted(pairs["attempts"]):
        test, target, receiver = triple
        body = lookup.get((target, receiver))
        returned = triple in pairs["returns"]
        require(not returned or receiver != "<null>", "null receiver returned")
        events.append(dict(
            test=test, target=target, receiver=receiver, returned=returned,
            attributed=test in targets[target]["roots"],
            implementation=body["body"] if body else None,
            bridges=body["bridges"] if body else None,
            counterHit=body["entered"] if body else None,
        ))

    def counts(rows):
        return dict(
            triples=len(rows), tests=len({e["test"] for e in rows}),
            targets=len({e["target"] for e in rows}),
            receiverPairs=len({(e["target"], e["receiver"]) for e in rows}),
            mappedBodies=len({e["implementation"] for e in rows if e["implementation"]}),
            unmapped=sum(e["implementation"] is None for e in rows),
            outsideStaticRoots=sum(not e["attributed"] for e in rows),
            byKind=Counter(targets[e["target"]]["kind"] for e in rows),
        )

    return dict(
        selected=len(selected), declarations=len(targets), attempts=counts(events),
        returns=counts([e for e in events if e["returned"]]),
        unseen=sorted(targets.keys() - {e["target"] for e in events}), events=events,
    )


def capture(targets, source, tmp):
    deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    require(Path(deps[0]).resolve() == jar.resolve(), "unexpected reference classpath")
    cp = os.pathsep.join([str(tmp), str((pilot / "target/classes").resolve()), *deps])
    tests = tmp / "compiled"
    tests.mkdir()
    run("javac", "-encoding", "UTF-8", "-proc:none", "-cp", cp, "-d", tests,
        *sorted(source.rglob("*.java")), timeout=90)
    run("javac", "-proc:none", "-cp", cp, "-d", tmp, probe, timeout=30)
    for file, keys in [("targets", targets), ("roots", roots(targets))]:
        (tmp / file).write_text("".join(k + "\n" for k in sorted(keys)))
    run("java", "-ea", *drawing_flags, "-Dfile.encoding=UTF-8", "-cp", cp,
        "ReceiverProbe", tmp, tests, cwd=pilot, timeout=120)
    return read(tmp / "observed.json")


def main():
    calls, hits, measured, receipt = dispatch.inputs()
    rows = dispatch.report(dispatch.Hierarchy(dispatch.scan()), calls, hits, measured)
    targets = {k: row for k, row in rows.items() if "candidates" in row}
    with TemporaryDirectory() as tmp:
        observed = capture(targets, pilot / "src/test/java", Path(tmp))
    result = analyze(targets, observed)
    result.update(binding=receipt["binding"], probe=sha(probe),
                  scope=sha(local / "api-scope.jsonl"))
    write(local / "receivers.json", result)
    print(result["returns"])


if __name__ == "__main__":
    main()
