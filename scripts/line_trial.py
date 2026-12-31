"""Diagnose a combined line-search trial. Any drift still returns a failure."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import candidate
import challenge
from common import jar, local, require, sha, write


def differences(expected, actual):
    require(expected.keys() == actual.keys(), "portable test set changed")
    return {
        k: {"expected": expected[k], "actual": actual[k]}
        for k in sorted(expected)
        if actual[k] != expected[k]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    args = parser.parse_args()
    checkout = args.checkout.resolve()
    report = local / "line-trial.json"
    report.unlink(missing_ok=True)
    libraries = list((checkout / "target").glob("openchemlib-*.jar"))
    require(len(libraries) == 1, "expected one freshly built candidate JAR")
    library = libraries[0]
    require(library.resolve() != jar.resolve(), "candidate must be a separate build")
    reference = candidate.identity(checkout, library)
    before = sha(library)
    expected = candidate.expected_outcomes([], reference["sha"])
    with TemporaryDirectory() as tmp:
        candidate.compare_graphs(library, reference, Path(tmp))
    delta = differences(expected, challenge.execute(library))
    require(
        candidate.identity(checkout, library) == reference and sha(library) == before,
        "candidate changed",
    )
    write(report, dict(reference=reference, jar=before, total=len(expected), drift=delta))
    print(len(expected), "portable checks,", len(delta), "differences.", report)
    return 2 if delta else 0


if __name__ == "__main__":
    raise SystemExit(main())
