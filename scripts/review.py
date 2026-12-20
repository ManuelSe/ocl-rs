"""Freeze review inputs. This evidence index cannot authorize a port."""

from collections import Counter
from common import Path, dump, hashlib, jar, local, lock, read, require, sha, write

manifest = Path("validation/review-inputs.json")


def digest(value):
    return hashlib.sha256(dump(value).encode()).hexdigest()


def generated(path):
    # Java source packages may themselves be called target or __pycache__.
    return path.is_relative_to("validation/java/target") or (
        path.is_relative_to("scripts")
        and path.parent.name == "__pycache__"
        and path.suffix == ".pyc"
    )


def tracked_inputs(path):
    # Refuse linked directories as well as files. A build may follow links
    # which a recursive file listing would silently omit.
    require(not path.is_symlink(), "linked review input " + str(path))
    if generated(path) or path == manifest:
        return
    if path.is_dir():
        for child in path.iterdir():
            yield from tracked_inputs(child)
    else:
        require(path.is_file(), "missing review input " + str(path))
        yield path


def inputs():
    groups = {
        "validation": ["validation"],
        "contracts": ["contracts"],
        "inventory": ["inventory"],
        "comparators": ["scripts"],
        "benchmarks": ["benchmarks"],
        "reference": ["upstream/upstream.lock"],
    }
    hashes = {}
    for key, roots in groups.items():
        paths = (file for root in roots for file in tracked_inputs(Path(root)))
        hashes[key] = {str(p): sha(p) for p in sorted(paths)}
    return dict(
        pin=lock["sha"],
        resources=digest(read(local / "build.json")["resources"]),
        files=hashes,
        scope=digest(hashes),
        status="pending-independent-review",
    )


def validate(index, current, suite, calls, gate, deviations):
    require(index == current, "stale review inputs")
    require(
        current["pin"] == lock["sha"]
        and current["scope"] == digest(current["files"])
        and current["status"] == "pending-independent-review",
        "invalid review binding",
    )
    require(
        suite["jar"] == read(local / "build.json")["jar"] == sha(jar),
        "wrong test artifact",
    )
    require(
        digest(calls) == digest(read("inventory/test-api.json"))
        and sha("inventory/test-api.json")
        == current["files"]["inventory"]["inventory/test-api.json"],
        "different method map",
    )
    expected = set(calls) - {"Runner.main", "StateTrace.main"}
    # origin inspects the code source of a class literal and calls no upstream method.
    require(
        {t for t in expected if not calls[t]} == {"PilotTest.origin"}, "unmapped suite"
    )
    require(
        type(suite["skipped"]) is int
        and suite["skipped"] == 0
        and Counter(suite["passed"]) == Counter(expected),
        "incomplete execution",
    )
    require(
        gate["gate"] == "CLOSED" and gate["pin"] == current["pin"] and gate["missing"],
        "premature gate change",
    )
    require(
        gate["unresolved"]
        and len(set(gate["unresolved"])) == len(deviations)
        and Counter(gate["unresolved"]) == Counter(d["id"] for d in deviations),
        "incomplete register",
    )
    require(
        all(
            d["test"] in expected
            and d["control"] in expected
            and d["test"] != d["control"]
            and d["pin"] == current["pin"]
            and d["status"] == "pending-maintainer-review"
            for d in deviations
        ),
        "disposition needs review",
    )


def check():
    from copy import deepcopy

    suite = read(local / "junit.json")
    calls = read("inventory/test-api.json")
    args = [
        read(manifest),
        inputs(),
        suite,
        calls,
        read("validation/gate.json"),
        read("validation/deviations/open.json"),
    ]
    validate(*args)
    changes = [
        lambda a: a[0].update(resources="stale"),
        lambda a: a[1]["files"]["validation"].update(
            {"validation/reference/provisional.json": "changed"}
        ),
        lambda a: a[2].update(skipped=1),
        lambda a: a[2]["passed"].pop(),
        lambda a: a[3].pop("BridgeTest.unminimizedBridgeheads"),
        lambda a: a[4].update(gate="OPEN"),
        lambda a: a[4].update(unresolved=[]),
        lambda a: a[5].pop(),
        lambda a: a[5][0].update(status="approved"),
        lambda a: a[2].update(jar="wrong"),
        lambda a: a[2]["passed"].__setitem__(
            0, "WrongClass." + a[2]["passed"][0].split(".")[-1]
        ),
        lambda a: a[2]["passed"].append(a[2]["passed"][0]),
        lambda a: a[3]["BridgeTest.unminimizedBridgeheads"].clear(),
        lambda a: a[5][0].update(control=a[5][0]["test"]),
        lambda a: a[5][0].update(pin="other"),
        lambda a: a[2].update(skipped=False),
        lambda a: (a[0].update(scope="invalid"), a[1].update(scope="invalid")),
    ]
    for change in changes:
        candidate = deepcopy(args)
        change(candidate)
        try:
            validate(*candidate)
        except ValueError:
            continue
        raise ValueError("review guard accepted damaged evidence")
    print(
        f"Review inputs matched, {len(changes)} evidence controls rejected. Rust CLOSED."
    )


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--candidate"]:
        write(local / "review-candidate.json", inputs())
    else:
        check()
