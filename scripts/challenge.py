"""Exercise proposed corrections in a separate JVM without touching the baseline."""

import os
from shutil import copyfile
from tempfile import TemporaryDirectory

from common import Path, drawing_flags, jar, local, pilot, read, require, run, sha, write

folder = Path("validation/deviations")
report = local / "challenge.json"


def selections():
    issues = read(folder / "open.json")
    regressions = {issue["test"] for issue in issues}
    controls = {issue["control"] for issue in issues}
    require(len(regressions) == len(issues) and not regressions & controls, "case roles")
    return regressions, controls


def methods():
    return set(read("inventory/test-api.json")) - {"Runner.main", "StateTrace.main"}


def execute(library):
    names = methods()
    if library.resolve() != jar.resolve():
        names.remove("PilotTest.origin")
    patch = folder / "expectations.patch"
    files = [s[6:] for s in patch.read_text().splitlines() if s.startswith("+++ b/")]
    known = {name.split(".")[0] + ".java" for name in names}
    require(files and len(files) == len(set(files)) and set(files) <= known, "patch files")
    with TemporaryDirectory() as scratch:
        tmp = Path(scratch)
        for name in files:
            copyfile(pilot / "src/test/java" / name, tmp / name)
        run("git", "apply", "--no-index", patch.resolve(), cwd=tmp)
        selected, result = tmp / "selected", tmp / "result"
        deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
        require(Path(deps[0]).resolve() == jar.resolve(), "unexpected classpath")
        cp = os.pathsep.join(
            [
                str(tmp),
                str(library.resolve()),
                str((pilot / "target/classes").resolve()),
                str((pilot / "target/test-classes").resolve()),
                *deps[1:],
            ]
        )
        run(
            "javac", "-proc:none", "-cp", cp, "-d", tmp,
            folder / "Challenge.java", *(tmp / f for f in files), timeout=60,
        )
        # NegativeReceptorImage catches bounds exceptions inside its ray loop.
        # Keep the normal JVM optimization for this workload in its own process.
        # In the other tests a full exception trace identifies the failure site.
        rays = {
            name for name in names
            if name.startswith(("DockingEngineTest.", "DockingReferenceTest.", "NativeRefinementTest.", "PolarImageTest.", "ReceptorGridTest."))
            or name == "ShapeTest.carbonCageVersusRemoteCage"
        }
        outcomes = {}
        for group, flags in ((names - rays, ["-XX:-OmitStackTraceInFastThrow"]), (rays, [])):
            if not group:
                continue
            selected.write_text("\n".join(sorted(group)) + "\n")
            result.unlink(missing_ok=True)
            run(
                "java", "-ea", *drawing_flags, *flags, "-cp", cp,
                "Challenge", selected, result, cwd=pilot, timeout=120,
            )
            batch = read(result)
            require(batch.keys() == group, "incomplete comparison batch")
            outcomes.update(batch)
        require(outcomes.keys() == names, "incomplete comparison")
        return dict(sorted(outcomes.items()))


def validate(outcomes):
    regressions, controls = selections()
    expected = read(folder / "observations.json")
    names = methods()
    require(regressions <= expected.keys() <= names, "comparison regression coverage")
    require(controls <= names - expected.keys(), "comparison control coverage")
    require(all(isinstance(v, str) and v and v != "pass" for v in expected.values()), "failure sites")
    require(outcomes.keys() == names, "missing or extra comparison outcome")
    changed = sorted(k for k in names if outcomes[k] != expected.get(k, "pass"))
    require(not changed, "unexpected comparison outcomes " + str(changed))


def check():
    report.unlink(missing_ok=True)
    outcomes = execute(jar)
    validate(outcomes)
    controls(outcomes)
    write(report, dict(jar=sha(jar), outcomes=outcomes))
    print("Corrected expectations on the pin", len(outcomes), "tested,",
          sum(v != "pass" for v in outcomes.values()), "expected differences")


def controls(outcomes):
    failures, witnesses = selections()
    fail, good = min(failures), min(witnesses)
    removed = outcomes.copy()
    removed.pop(fail)
    for broken in (
        removed,
        {**outcomes, "extra": None},
        {**outcomes, fail: "pass"},
        {**outcomes, fail: outcomes[fail] + "0"},
        {**outcomes, good: outcomes[fail]},
    ):
        try:
            validate(broken)
        except ValueError:
            continue
        raise ValueError("accepted damaged correction evidence")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Require every proposed correction in a candidate JAR")
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    require(args.candidate.is_file(), "missing candidate JAR")
    print("Candidate SHA-256", sha(args.candidate))
    results = execute(args.candidate)
    failures = {k: v for k, v in results.items() if v != "pass"}
    require(not failures, "candidate mismatches " + str(failures))
    print("All", len(results), "comparisons passed")
