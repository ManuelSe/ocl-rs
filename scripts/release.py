"""Check consistency of a release evidence packet. This module cannot authorize a port."""

from datetime import date
import math
import re
from common import require
from review import digest


def label(value):
    require(
        isinstance(value, str) and value.strip() == value and value,
        "empty or padded label",
    )


def names(values, empty=False):
    require(isinstance(values, list) and (empty or values), "invalid list")
    for item in values:
        label(item)
    require(len(values) == len(set(values)), "duplicates")
    return set(values)


def fields(obj, expected):
    require(
        isinstance(obj, dict) and set(obj) == set(expected),
        "unexpected or missing fields",
    )


def keys(obj, empty=False):
    require(isinstance(obj, dict), "expected object")
    return names(list(obj), empty)


def check_measurement(role, plan, evidence, tests, original):
    """Recompute coverage and mutant kills using the externally reviewed scope."""
    fields(plan, ["units", "minimum", "rationale"])
    label(plan["rationale"])
    units = keys(plan["units"], empty=True)
    fields(evidence, ["observed", "total", "covered"])
    fields(evidence["observed"], units)
    fields(original, units)
    total = covered = 0
    for unit in units:
        expected = plan["units"][unit]
        actual = evidence["observed"][unit]
        if role.endswith("/mutation"):
            # An explicit empty list records a survivor. Missing output is an error.
            eligible = names(expected)
            witnesses = names(actual, empty=True)
            require(witnesses <= eligible <= tests, "unknown or ineligible kill")
            require(witnesses == names(original[unit], empty=True),
                    "different mutation witnesses")
            total += 1
            covered += bool(witnesses)
        else:
            # Per-class line and branch counts, including zero-branch classes.
            require(type(expected) is int and expected >= 0, "bad denominator")
            require(type(actual) is int and 0 <= actual <= expected, "bad hit count")
            row = original[unit]
            fields(row, ["total", "covered"])
            require(type(row["total"]) is int and row["total"] == expected,
                    "different class denominator")
            require(type(row["covered"]) is int and row["covered"] == actual,
                    "different class hits")
            total += expected
            covered += actual
    for key, value in (("total", total), ("covered", covered)):
        require(type(evidence[key]) is int and evidence[key] == value, "bad " + key)
    minimum = plan["minimum"]
    require(type(minimum) is int and 0 <= minimum <= total, "invalid minimum")
    require(covered >= minimum, "below reviewed minimum")


def fingerprint(value):
    require(isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value), "bad digest")


def check_science(plan, report, decision, tests, outcomes):
    """Use reviewed, comparator-normalized outcomes for the two named cases."""
    fields(plan, ["reproduction", "control", "basis"])
    label(plan["basis"])
    evidence = report["evidence"]
    fields(evidence, ["reproduction", "control"])
    witnesses = set()
    inputs = set()
    for key in ("reproduction", "control"):
        expected = plan[key]
        fields(expected, ["test", "case", "pinned", "scientific"])
        label(expected["test"])
        witnesses.add(expected["test"])
        for field in ("case", "pinned", "scientific"):
            fingerprint(expected[field])
        inputs.add(expected["case"])
        observed = evidence[key]
        fields(observed, ["test", "case", "characterization", "correction"])
        require(observed["test"] == expected["test"], "wrong scientific witness")
        require(observed["case"] == expected["case"], "wrong scientific case")
        require(observed["characterization"] == expected["pinned"], "unexpected pin")
        require(observed["correction"] == expected["scientific"], "incorrect result")
        # Different issues can cite the same observation, even in different roles.
        source = (report["input"], plan["basis"], expected["test"], expected["case"])
        outcome = (observed["characterization"], observed["correction"])
        require(outcomes.setdefault(source, outcome) == outcome,
                "conflicting scientific observations")
        mismatch = key == "reproduction" and decision["status"] == "bounded-exception"
        require((expected["pinned"] != expected["scientific"]) == mismatch,
                "disposition contradicts observation")
    require(len(witnesses) == len(inputs) == 2 and witnesses <= tests,
            "missing reproduction or control")


def check_replay(plan, evidence, tests):
    """Compare only reviewed deterministic projections, keeping raw hashes separately."""
    fields(plan, ["projections", "rationale"])
    label(plan["rationale"])
    expected = plan["projections"]
    require(keys(expected) <= tests, "unknown replay test")
    for value in expected.values():
        fingerprint(value)
    captures = keys(evidence)
    require(len(captures) >= 2, "missing replay")
    for capture in evidence.values():
        fields(capture, ["raw", "projections"])
        fingerprint(capture["raw"])
        require(capture["projections"] == expected, "different replay")


def positive(value):
    require(type(value) is int and value > 0, "invalid positive count")


def check_corpus(plan, evidence):
    """Account for each selected record in order, including expected parse failures."""
    fields(plan, ["development", "reserved", "grouping"])
    label(plan["grouping"])
    seen = set()
    partitions = {}
    for split in ("development", "reserved"):
        rows = plan[split]
        require(isinstance(rows, list) and rows, "missing split")
        for row in rows:
            needed = ["id", "raw", "transformed", "family"]
            if split == "reserved":
                needed.extend(["status", "result"])
            fields(row, needed)
            label(row["id"])
            require(row["id"] not in seen, "repeated or leaked case")
            seen.add(row["id"])
            # Raw and transformed are both hashes of bytes. The same input
            # may be normalized on one path and supplied directly on another.
            for key in ("raw", "transformed", "family"):
                fingerprint(row[key])
                kind = "family" if key == "family" else "content"
                owner = partitions.setdefault((kind, row[key]), split)
                require(owner == split, "split overlap")
            if split == "reserved":
                fingerprint(row["result"])
                require(row["status"] in ("ok", "rejected"), "unreviewed outcome")
    fields(evidence, ["records"])
    require(evidence["records"] == plan["reserved"], "unexpected release observations")


def check_benchmark(plan, evidence):
    """Keep timed work separate from warmup and require each fork to verify its output."""
    fields(evidence, keys(plan))
    for name, workload in plan.items():
        fields(workload, ["forks", "operations", "warmupNs", "result"])
        fingerprint(workload["result"])
        positive(workload["operations"])
        positive(workload["warmupNs"])
        forks = evidence[name]
        fields(forks, names(workload["forks"]))
        for sample in forks.values():
            fields(sample, ["operations", "warmupNs", "elapsedNs", "result"])
            for key in ("operations", "warmupNs", "elapsedNs"):
                positive(sample[key])
            require(sample["warmupNs"] >= workload["warmupNs"], "short warmup")
            require(sample["operations"] == workload["operations"], "wrong batch")
            require(sample["result"] == workload["result"], "incorrect timed result")


def check_stochastic(plan, evidence):
    """Recompute paired binary differences with a reviewed simultaneous error bound."""
    fields(evidence, keys(plan))
    for name, study in plan.items():
        fields(study, ["seeds", "radius", "margin", "powerBps", "basis"])
        label(study["basis"])
        seeds = study["seeds"]
        n = len(names(seeds))
        for key in ("radius", "margin", "powerBps"):
            positive(study[key])
        # Two tails, a range of two and a 1% family risk for this rehearsal.
        minimum = math.ceil(math.sqrt(2 * n * math.log(200 * len(plan))))
        require(study["radius"] >= minimum, "understated sampling uncertainty")
        require(study["radius"] < study["margin"] <= n, "invalid count bounds")
        # At zero expected difference, rejection requires |sum| >= margin - radius.
        # Bound both tails across endpoints, independently of the observed data.
        power = study["powerBps"]
        require(power < 10000, "impossible requested power")
        slack = study["margin"] - study["radius"]
        required = math.ceil(math.sqrt(2 * n * math.log(20000 * len(plan) / (10000 - power))))
        require(slack >= required, "insufficient power at zero difference")
        data = evidence[name]
        fields(data, ["seeds", "left", "right"])
        require(data["seeds"] == seeds, "wrong seed schedule")
        for side in ("left", "right"):
            values = data[side]
            require(isinstance(values, list) and len(values) == n, "missing sample")
            require(all(type(v) is int and v in (0, 1) for v in values), "nonbinary sample")
        delta = abs(sum(data["left"]) - sum(data["right"]))
        require(delta + study["radius"] < study["margin"], "inconclusive interval")


def protocol_digest(scope):
    """Fingerprint the measurement rules retained before collecting observations."""
    return digest({k: scope[k] for k in ("measurements", "benchmark", "stochastic")})


def check_packet(scope, runs, packet, review, trusted, reports, *, current):
    """Validate an externally authenticated review against independently supplied scope and runs.

    The caller must obtain the trusted digest separately. No value read
    from the packet or review supplies that trust. Supply current input
    hashes for the build and every report role independently of the packet.
    Supply the original report digests separately, before archive assembly.
    Supply component classifications and behavior names from the original
    inventory review, including grouped signatures with no direct calls.
    Supply per-test calls, class counters and mutant outcomes from the
    original execution, including zero counts and surviving mutants.
    Supply the planned measurement rules as a digest recorded before
    collection. A review of the resulting packet cannot replace that record.
    Production has no anchor.
    """
    require(trusted and digest(review) == trusted, "untrusted review")
    fields(review, "decision reviewer date findings scope packet".split())
    fields(
        packet, "scope observations components operations domains dispositions".split()
    )
    fields(
        scope,
        "binding authors components signatures domains tests unknowns artifacts measurements discrepancies replay release benchmark stochastic".split(),
    )
    fields(runs, "binding passed skipped failed calls artifacts".split())
    require(review["decision"] == "accepted", "pending review")
    require(review["packet"] == digest(packet), "unreviewed packet revision")
    require(review["scope"] == digest(scope) == packet["scope"], "different scope")
    require(packet["observations"] == digest(runs), "different observations")
    label(review["findings"])
    label(review["reviewer"])
    require(date.fromisoformat(review["date"]) <= date.today(), "future review")
    authors = names(scope["authors"])
    require(
        review["reviewer"].casefold() not in {a.casefold() for a in authors},
        "self review",
    )
    require(scope["unknowns"] == [], "unclassified inventory")

    binding = scope["binding"]
    fields(binding, "pin jar resources corpus tests comparators inventory".split())
    for role, value in binding.items():
        size = 40 if role == "pin" else 64
        require(re.fullmatch(r"[0-9a-f]{%d}" % size, value), "invalid " + role)
    require(runs["binding"] == binding, "different execution inputs")
    fields(current, [
        "binding", "inputs", "outputs", "calls", "coverage", "kills",
        "components", "behaviors", "protocol",
    ])
    require(current["binding"] == binding, "stale execution inputs")
    require(current["protocol"] == protocol_digest(scope), "changed measurement protocol")
    tests = names(scope["tests"])
    require(names(runs["passed"]) == tests, "suite")
    require(runs["skipped"] == [] and runs["failed"] == [], "unsuccessful tests")
    signatures = keys(scope["signatures"])
    fields(current["behaviors"], signatures)
    for signature in signatures:
        require(
            keys(scope["signatures"][signature]) == names(current["behaviors"][signature]),
            "changed behavior requirements",
        )
    fields(runs["calls"], tests)
    fields(current["calls"], tests)
    for test, called in runs["calls"].items():
        actual = names(called, empty=True)
        require(actual <= signatures, "unclassified call")
        require(actual == names(current["calls"][test], empty=True), "changed test calls")

    domains = keys(scope["domains"])
    issues = keys(scope["discrepancies"], empty=True)
    roles = {"benchmark", "replay", "release", "stochastic", "ci"}
    measurements = {
        f"{d}/{r}" for d in domains for r in ("branches", "lines", "mutation")
    }
    fields(scope["measurements"], measurements)
    mutations = {d + "/mutation" for d in domains}
    fields(current["kills"], mutations)
    fields(current["coverage"], measurements - mutations)
    roles.update(measurements)
    roles.update(i + "/scientific" for i in issues)
    fields(scope["artifacts"], roles)
    require(current["inputs"] == scope["artifacts"], "different measurement inputs")
    fields(current["outputs"], roles)
    fields(runs["artifacts"], roles)
    fields(reports, roles)
    execution = digest(binding)
    for role, result in runs["artifacts"].items():
        fields(result, ["input", "output", "passed"])
        require(result["input"] == scope["artifacts"][role], "wrong input " + role)
        require(result["passed"] is True, "unsuccessful " + role)
        for key in ("input", "output"):
            require(
                re.fullmatch(r"[0-9a-f]{64}", result[key]), "missing digest " + role
            )

        report = reports[role]
        fields(report, ["role", "binding", "input", "passed", "evidence"])
        require(report["role"] == role, "different report role")
        require(report["binding"] == execution, "different report execution inputs")
        require(report["input"] == result["input"], "different report input")
        require(report["passed"] is True, "failed report")
        keys(report["evidence"])
        if role in measurements:
            original = current["kills" if role in mutations else "coverage"][role]
            check_measurement(role, scope["measurements"][role], report["evidence"],
                              tests, original)
        elif role == "release":
            check_corpus(scope[role], report["evidence"])
        elif role == "benchmark":
            check_benchmark(scope[role], report["evidence"])
        elif role == "stochastic":
            check_stochastic(scope[role], report["evidence"])
        elif role == "replay":
            check_replay(scope["replay"], report["evidence"], tests)
        elif role == "ci":
            ci = report["evidence"]
            fields(ci, ["run", "passed", "failed", "skipped"])
            label(ci["run"])
            require(names(ci["passed"]) == tests and ci["failed"] == ci["skipped"] == [],
                    "incomplete CI")
        require(digest(report) == result["output"], "different report output")
        require(result["output"] == current["outputs"][role], "changed report " + role)

    components = keys(scope["components"])
    require(current["components"] == scope["components"], "changed component inventory")
    fields(packet["components"], components)
    for component, record in packet["components"].items():
        fields(record, ["classification", "rationale"])
        require(
            record["classification"] == scope["components"][component]
            and record["classification"] in {"compute", "noncomputational"},
            "classification",
        )
        label(record["rationale"])

    fields(packet["operations"], signatures)
    for signature, evidence in packet["operations"].items():
        required = scope["signatures"][signature]
        fields(evidence, keys(required))
        for behavior, witness in evidence.items():
            test, target = witness["test"], witness["target"]
            require(test in names(required[behavior]) <= tests, "wrong witness")
            require(target in runs["calls"][test], "unexercised target")
            if target == signature:
                fields(witness, ["test", "target"])
            else:
                fields(witness, ["test", "target", "equivalence"])
                label(witness["equivalence"])
                require(
                    behavior in scope["signatures"][target]
                    and packet["operations"][target][behavior]["target"] == target,
                    "unresolved group representative",
                )
                require(
                    test in names(scope["signatures"][target][behavior]),
                    "wrong representative witness",
                )

    fields(packet["domains"], domains)
    for name, domain in packet["domains"].items():
        required = scope["domains"][name]
        fields(required, ["independent", "boundary", "negative"])
        fields(domain, [*required, "limitations"])
        for role in required:
            require(domain[role] in names(required[role]) <= tests, "wrong " + role)
        require(domain["negative"] != domain["independent"], "missing negative control")
        label(domain["limitations"])

    fields(packet["dispositions"], issues)
    outcomes = {}
    for issue, decision in packet["dispositions"].items():
        fields(decision, ["status", "bounds", "reason"])
        require(decision["status"] in {"resolved", "bounded-exception"}, "open finding")
        label(decision["bounds"])
        label(decision["reason"])
        check_science(scope["discrepancies"][issue],
                      reports[issue + "/scientific"], decision, tests, outcomes)


def consistent(scope, runs, packet, review, trusted, reports, *, current):
    try:
        check_packet(scope, runs, packet, review, trusted, reports, current=current)
    except (
        KeyError,
        TypeError,
        AttributeError,
        ValueError,
        OverflowError,
        RecursionError,
    ):
        return False
    return True
