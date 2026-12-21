"""Bind successful validation stages to local files. No release authorization."""

import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
from copy import deepcopy
from common import up, jar, local, lock, read, require, sha, write
import review
import scope

outputs = {
    "verify": ["junit.json", "challenge.json"],
    "coverage-java": [
        "junit.json",
        "metrics.json",
        "reach.json",
        "scope.json",
        "jacoco.xml",
        "api-scope.jsonl",
        "unentered.json",
    ],
    "mutation-java": ["mutations.json", "domain-mutations.json"],
}
report = local / "run-evidence.json"


def path(stage):
    return local / ("completed-" + stage + ".json")


def invalidate(stage):
    report.unlink(missing_ok=True)
    if stage in outputs:
        path(stage).unlink(missing_ok=True)


def binding():
    inputs = review.inputs()
    build = read(local / "build.json")
    require(build["jar"] == sha(jar) and build["inputs"]["pin"] == lock, "wrong JAR")
    return dict(
        pin=lock["sha"],
        jar=build["jar"],
        inputs=review.digest(inputs),
        build=review.digest(build),
    )


def receipt(stage, bound):
    return dict(
        command=stage,
        binding=bound,
        outputs={name: sha(local / name) for name in outputs[stage]},
    )


def finish(stage, start):
    require(start == binding(), "inputs changed during " + stage)
    write(path(stage), receipt(stage, start))


def check(actual, expected):
    require(review.digest(actual) == review.digest(expected), "missing or stale stage")


def controls(stages):
    changes = [
        lambda s: s.pop("verify"),
        lambda s: s["verify"]["outputs"].pop("challenge.json"),
        lambda s: s["verify"]["binding"].update(jar="0" * 64),
        lambda s: s["coverage-java"]["outputs"].pop("jacoco.xml"),
        lambda s: s["coverage-java"]["outputs"].update(extra="0" * 64),
        lambda s: s["mutation-java"].update(command="verify"),
        lambda s: s["mutation-java"]["outputs"].update(
            {"domain-mutations.json": "0" * 64}
        ),
    ]
    for change in changes:
        copy = deepcopy(stages)
        change(copy)
        try:
            check(copy, stages)
        except ValueError:
            continue
        raise ValueError("accepted damaged execution record")
    return len(changes)


def validate_mutants(graph, domain):
    from mutations import changes, domain_specs

    def changed(owner, before, after):
        source = up / "src/main/java/com/actelion/research/chem" / (owner + ".java")
        content = source.read_text()
        require(
            before != after and content.count(before) == 1, "mutant source " + owner
        )
        return hashlib.sha256(content.replace(before, after).encode()).hexdigest()

    for row, (owner, old, new, case, predicate) in zip(graph, changes, strict=True):
        require(
            row["case"] == case
            and predicate in row["caught"]
            and row["source"]
            == changed(owner, "return " + old + ";", "return " + new + ";"),
            "changed graph witness " + case,
        )
    for row, (owner, old, new, suite, method, prefix) in zip(
        domain, domain_specs(), strict=True
    ):
        require(
            row
            == dict(
                owner=owner,
                mutated=changed(owner, old, new),
                test=suite + "." + method,
                assertion=prefix,
            ),
            "changed domain witness " + owner,
        )


def replay_coverage():
    import metrics

    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        metrics.summarize(local / "jacoco.xml", root)
        for name in outputs["coverage-java"]:
            if name not in ("junit.json", "jacoco.xml"):
                require(sha(root / name) == sha(local / name), "inconsistent " + name)


def collect():
    invalidate("evidence-java")
    bound = binding()
    stages = {name: read(path(name)) for name in outputs}
    check(stages, {name: receipt(name, bound) for name in outputs})
    calls = read("inventory/test-api.json")
    suite = read(local / "junit.json")
    gate = read("validation/gate.json")
    issues = read("validation/deviations/open.json")
    review.validate(read(review.manifest), review.inputs(), suite, calls, gate, issues)
    import challenge

    comparison = read(challenge.report)
    require(comparison["jar"] == sha(jar), "wrong comparison library")
    challenge.validate(comparison["outcomes"])
    measured = read(local / "scope.json")
    require(
        measured["records"] == sha(local / "api-scope.jsonl")
        and measured["inventory"] == sha("inventory/generated.json")
        and measured["tests"] == sha("inventory/test-api.json")
        and measured["classification"] == sha(scope.__file__),
        "scope mapping",
    )
    for file in ["scope", "metrics", "reach", "domain-mutations", "mutations"]:
        current = read(local / (file + ".json"))
        require(current["jar"] == bound["jar"], "different JAR " + file)
        if file not in ("domain-mutations", "mutations"):
            require(current["pin"] == bound["pin"], "different pin " + file)

    mutations = read(local / "domain-mutations.json")["killed"]
    graph = read(local / "mutations.json")["killed"]
    for rows, field in [(graph, "source"), (mutations, "mutated")]:
        require(rows and len({r[field] for r in rows}) == len(rows), "duplicate mutant")
    validate_mutants(graph, mutations)
    replay_coverage()
    groups = Counter()
    for row in mutations:
        require(row["test"] in suite["passed"], "unexecuted mutation witness")
        owner = scope.chem + row["owner"].replace("/", ".")
        groups[scope.domain(owner)] += 1
    # These six have state-trace witnesses. Keep their own record format.
    require(len(graph) == 6 and len(mutations) == 40, "unexpected mutation inventory")
    require(binding() == bound, "changed during collection")
    check(stages, {name: read(path(name)) for name in outputs})
    check(stages, {name: receipt(name, bound) for name in outputs})
    write(
        report,
        dict(
            gate="CLOSED",
            status="pending-independent-review",
            stages=stages,
            controls=controls(stages),
            junit=len(suite["passed"]),
            pending=len(issues),
            domainMutations=dict(groups),
            graphMutations=len(graph),
            missing=gate["missing"],
        ),
    )
    print(
        "Checked",
        len(suite["passed"]),
        "tests and",
        len(graph) + len(mutations),
        "mutants against the same inputs. Rust CLOSED.",
    )
