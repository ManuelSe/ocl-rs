"""Observe virtual receivers at test call sites without altering the reference build."""

from collections import Counter
import os
from tempfile import TemporaryDirectory

import dispatch
from common import Path, drawing_flags, jar, local, pilot, read, require, run, sha, write

probe = Path("validation/differential/ReceiverProbe.java")


def roots(targets):
    return {test for target in targets.values() for test in target["roots"]}


def analyze(targets, observations, *, require_returns=True):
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
    require(not require_returns or pairs["returns"], "no successful call observed")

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


def alias_map(index, targets):
    """Only permit inherited interface references with one known declaring method."""
    aliases = {key: key for key in targets}
    for owner in index.faces:
        if not index.flags[owner] & dispatch.INTERFACE:
            continue
        ancestors = index.ancestors(owner)
        for key in targets:
            name, signature = key.split("#")
            if owner == name or name not in ancestors:
                continue
            choices = {a + "#" + signature for a in ancestors} & index.flags.keys()
            if choices == {key}:
                aliases[owner + "#" + signature] = key
    return aliases


def replay(targets, index, missed, tmp, cp, tests):
    # Run only the test roots for declarations that had no direct observation.
    # Each child JVM has just one selected test, even on a reused Swing thread.
    subset = {k: targets[k] for k in missed}
    if not subset:
        return []
    aliases = alias_map(index, subset)
    events = []
    for test in sorted(roots(subset)):
        selected = {k: v for k, v in aliases.items() if test in subset[v]["roots"]}
        capture = launch(selected, [test], tmp, cp, tests)
        single = {k: dict(targets[v], roots=[test]) for k, v in selected.items()}
        # One root can cite a method that only another root exercises.
        if not capture["attempts"]:
            require(capture == dict(tests=[test], attempts={}, returns={}), "empty replay")
            continue
        for event in analyze(single, capture, require_returns=False)["events"]:
            event["symbolic"] = event["target"]
            event["target"] = selected[event["symbolic"]]
            events.append(event)
    return events


def launch(targets, names, tmp, cp, tests):
    for file, keys in [("targets", targets), ("roots", names)]:
        (tmp / file).write_text("".join(k + "\n" for k in sorted(keys)))
    observed = tmp / "observed.json"
    observed.unlink(missing_ok=True)
    run("java", "-ea", *drawing_flags, "-Dfile.encoding=UTF-8", "-cp", cp,
        "ReceiverProbe", tmp, tests, cwd=pilot, timeout=120)
    return read(observed)


def compile_tests(source, tmp):
    deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    require(Path(deps[0]).resolve() == jar.resolve(), "unexpected reference classpath")
    cp = os.pathsep.join([str(tmp), str((pilot / "target/classes").resolve()), *deps])
    tests = tmp / "compiled"
    tests.mkdir()
    run("javac", "-encoding", "UTF-8", "-proc:none", "-cp", cp, "-d", tests,
        *sorted(source.rglob("*.java")), timeout=90)
    run("javac", "-proc:none", "-cp", cp, "-d", tmp, probe, timeout=30)
    return cp, tests


def capture(targets, source, tmp):
    return launch(targets, roots(targets), tmp, *compile_tests(source, tmp))


def collect(targets, index):
    with TemporaryDirectory() as scratch:
        tmp = Path(scratch)
        cp, tests = compile_tests(pilot / "src/test/java", tmp)
        result = analyze(targets, launch(targets, roots(targets), tmp, cp, tests))
        events = replay(targets, index, result["unseen"], tmp, cp, tests)
        result["isolated"] = events
        result["stillUnseen"] = sorted(set(result["unseen"]) - {e["target"] for e in events})
        return result


def main():
    calls, hits, measured, receipt = dispatch.inputs()
    index = dispatch.Hierarchy(dispatch.scan())
    rows = dispatch.report(index, calls, hits, measured)
    targets = {k: row for k, row in rows.items() if "candidates" in row}
    result = collect(targets, index)
    result.update(binding=receipt["binding"], probe=sha(probe),
                  scope=sha(local / "api-scope.jsonl"))
    write(local / "receivers.json", result)
    print(result["returns"])


if __name__ == "__main__":
    main()
