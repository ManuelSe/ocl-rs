"""Measure attempted and normally returned JUnit call instructions in two orders."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import argparse
import os

from common import Path, drawing_flags, jar, local, pilot, read, require, run, sha, write
import dispatch
import method_panel as panel
import method_windows as windows
import receivers

PROBE = Path("validation/differential/CallWindows.java")


def aliases(index):
    declared = defaultdict(set)
    for key in index.flags:
        if "#" in key:
            owner, member = key.split("#", 1)
            if not member.startswith("<"):
                declared[owner].add(member)
    result = {}
    for owner in sorted(index.parents):
        choices = defaultdict(list)
        for base in index.ancestors(owner) - {owner}:
            for member in declared[base] - declared[owner]:
                choices[member].append(base + "#" + member)
        for symbol, targets in sorted(choices.items()):
            if len(targets) == 1:
                result[owner + "#" + symbol] = targets[0]
    return result


def observations(entries, selected):
    require(set(entries["records"]) == {n for n, _ in selected}, "incomplete run")
    seen = set()
    for name, values in entries["records"].items():
        before = set(values.get("before", []))
        after = set(values.get("after", []))
        refs = set(values.get("reference", []))
        require(after <= before <= set(entries["candidates"]), "events")
        require(refs <= set(entries["references"]), "reference")
        for phase, keys in (("before", before), ("after", after), ("reference", refs)):
            seen.update((name, k, phase) for k in keys if (name, k) in selected)
    return seen


def launch(tmp, cp, tests, batch, number, owners, labels):
    answers = []
    for order in (0, 1):
        dst = tmp / f"{number}-{order}"
        dst.mkdir()
        roots = sorted({n for n, _ in batch}, reverse=bool(order))
        (dst / "owners").write_text(owners)
        (dst / "aliases").write_text(labels)
        (dst / "roots").write_text("\n".join(roots) + "\n")
        flags = ["-XX:-OmitStackTraceInFastThrow"] if number == 6 else []
        run(
            "java",
            "-ea",
            "-Xmx1g",
            "-XX:ActiveProcessorCount=2",
            *drawing_flags,
            "-Dfile.encoding=UTF-8",
            *flags,
            "-cp",
            str(dst) + os.pathsep + cp,
            "CallWindows",
            tests,
            dst,
            cwd=pilot,
            timeout=480,
        )
        answers.append(observations(read(dst / "hits.json"), batch))
    return answers


def summarize(pairs, missing, forward, reverse):
    require(missing <= pairs, "missing partition")
    common = forward & reverse
    phases = defaultdict(set)
    for t, k, how in common:
        phases[t, k].add(how)
    counts = Counter()
    partitions = defaultdict(list)
    for t, k in sorted(pairs):
        state = "unmatched" if (t, k) in missing else "matched"
        events = phases[t, k]
        mode = (
            "returned"
            if "after" in events
            else (
                "attempted"
                if "before" in events
                else "reference" if "reference" in events else "unseen"
            )
        )
        counts[state + "/" + mode] += 1
        partitions[state + "/" + mode].append((t, k))
    return dict(
        counts=dict(counts),
        pairs=len(pairs),
        groups=partitions,
        different=sorted(forward ^ reverse),
        both=sorted(common),
    )


def receiver_routes(index, missing, names, observed):
    """Keep replay observations separate from the original pair of test runs."""
    selected = {t for t, _ in missing}
    require(observed["tests"] == sorted(selected), "receiver tests")
    rows = set()
    for test, values in observed["returns"].items():
        attempts = observed["attempts"].get(test, ())
        require(test in selected and set(values) <= set(attempts), "unexpected return")
        for entry in values:
            symbolic, receiver = entry.split("\t")
            require(symbolic in names and receiver != "<null>", "receiver")
            declaration = names[symbolic]
            if (test, declaration) not in missing:
                continue
            body = index.body(receiver, declaration.split("#", 1)[1])
            target, bridges = body or ("", ())
            rows.add((test, declaration, receiver, target, bridges))
    by_pair = defaultdict(set)
    for test, declaration, receiver, target, bridges in rows:
        by_pair[test, declaration].add(target)
    return dict(
        observed=sorted(rows),
        other=sorted(
            pair
            for pair, targets in by_pair.items()
            if "" not in targets and pair[1] not in targets
        ),
        same=sorted(pair for pair, targets in by_pair.items() if pair[1] in targets),
        unresolved=sorted(
            pair
            for pair in missing
            if not by_pair[pair] or ("" in by_pair[pair] and pair[1] not in by_pair[pair])
        ),
    )


def follow(index, report, inherited, tmp, cp, tests):
    missing = set(report["groups"].get("unmatched/returned", ()))
    if not missing:
        return {}
    names = {key: key for test, key in missing}
    names.update({k: v for k, v in inherited.items() if v in names})
    observed = receivers.launch(names, {test for test, key in missing}, tmp, cp, tests)
    return receiver_routes(index, missing, names, observed)


def measure(src, probe, jobs):
    baseline = read(src)
    receipt = dispatch.inputs()[-1]
    require(
        baseline["binding"] == receipt["binding"]
        and baseline["scope"] == sha(local / "api-scope.jsonl")
        and baseline["probe"] == sha(windows.PROBE),
        "panel",
    )
    groups, _ = panel.partition(windows.pairs(panel.select()))
    pairs = set().union(*groups.values())
    missing = {tuple(x) for x in baseline["missing"] if x[0] not in panel.PROTOCOLS}
    matched = {
        (t, k)
        for k, names in baseline["matches"].items()
        for t in names
        if t not in panel.PROTOCOLS
    }
    require(not missing & matched and missing | matched == pairs, "peer comparison")
    index = dispatch.Hierarchy(dispatch.scan())
    owners = "\n".join(sorted(index.parents)) + "\n"
    inherited = aliases(index)
    labels = "".join(f"{k}\t{v}\n" for k, v in sorted(inherited.items()))
    with TemporaryDirectory() as work:
        tmp = Path(work)
        cp, tests = receivers.compile_tests(panel.TEST_SOURCE, tmp)
        run(
            "javac",
            "-proc:none",
            "-cp",
            cp,
            "-d",
            tmp,
            probe,
            probe.with_name("CallLog.java"),
            timeout=60,
        )
        with ThreadPoolExecutor(jobs) as pool:
            jobs = {
                i: pool.submit(launch, tmp, cp, tests, batch, i, owners, labels)
                for i, batch in groups.items()
            }
            hits = [j.result() for j in jobs.values()]
        report = summarize(pairs, missing, *[set().union(*(h[i] for h in hits)) for i in (0, 1)])
        report["routes"] = follow(index, report, inherited, tmp, cp, tests)
    require(receipt == dispatch.inputs()[-1], "changed evidence")
    report.update(
        panel=sha(src),
        probe=sha(probe),
        logger=sha(probe.with_name("CallLog.java")),
        receiver=sha(receivers.probe),
        binding=receipt["binding"],
        analysis=sha(Path(__file__)),
    )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--panel", type=Path, default=local / "method-panel.json")
    cli.add_argument("--output", type=Path, default=local / "call-windows.json")
    cli.add_argument("--probe", type=Path, default=PROBE)
    cli.add_argument("--jobs", type=int, choices=(1, 2), default=1)
    args = cli.parse_args()
    report = measure(args.panel, args.probe, args.jobs)
    write(args.output, report)
    print(report["counts"], len(report["different"]))
