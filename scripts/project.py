#!/usr/bin/env python3
import argparse, platform, re, shutil, sys, tempfile, venv, zipfile
import xml.etree.ElementTree as ET
from common import (
    drawing_flags,
    Path,
    os,
    subprocess,
    hashlib,
    root,
    up,
    local,
    pilot,
    source,
    jar,
    require,
    read,
    write,
    sha,
    run,
    output,
    git,
    java,
    lock,
    loads,
)
import checks, maven, catalog, states, metrics

commands = "evidence-java population-java ensemble-java history-java setup doctor build-java inventory test-java reference-candidate verify benchmark-java coverage-java mutation-java upstream-check status port-component runner".split()
env = Path(".cache/venv/bin/python")


def doctor():
    require(sys.version_info >= (3, 12), "install Python 3.12+ with venv")
    for tool in ["git", "java", "javac"]:
        require(shutil.which(tool), "install " + tool)
    require((up / "pom.xml").exists(), "initialize with git submodule update --init")
    require(
        git("rev-parse", "HEAD")
        == lock["sha"]
        == output("git", "ls-files", "-s", up).split()[1],
        "gitlink/pin mismatch",
    )
    require(
        output(
            "git", "config", "-f", ".gitmodules", "submodule.upstream/openchemlib.url"
        )
        == lock["url"],
        "submodule URL",
    )
    require(not git("status", "--porcelain", "--untracked-files=all"), "dirty upstream")
    require(
        ET.parse(up / "pom.xml").findtext("{*}version") == lock["version"],
        "POM mismatch",
    )
    require(maven.mvn.exists() and env.exists(), "run setup")
    from importlib.metadata import version

    for dep in Path("scripts/requirements.txt").read_text().splitlines():
        package, expected = dep.split("==")
        require(version(package) == expected, "rerun setup to install " + dep)
    jdk = output("javac", "-version", stderr=subprocess.STDOUT)
    mv = output(maven.mvn, "-v")
    require(
        jdk.startswith("javac 21.")
        and "Java version: 21." in mv
        and "Apache Maven 3.9.9" in mv
        and 'version "21.' in output("java", "-version", stderr=subprocess.STDOUT),
        "use JDK 21 and Maven 3.9.9",
    )
    print(
        output("git", "--version"),
        lock["sha"],
        jdk,
        "Maven 3.9.9",
        platform.python_version(),
        file=sys.stderr,
    )


def mvn(folder, *goals):
    run(
        maven.mvn,
        "-B",
        "-ntp",
        "-q",
        "-Dmaven.repo.local=" + str(root / ".cache/m2"),
        "-f",
        folder / "pom.xml",
        *goals,
        stdout=sys.stderr
    )


def build():
    doctor()
    inputs = dict(
        pin=lock, recipe=sha("scripts/source.xml"), jdk=output("javac", "-version")
    )
    old = local / "build.json"
    stamp = read(old) if old.exists() else {}
    if not (
        jar.exists()
        and stamp.get("inputs") == inputs
        and stamp.get("jar") == sha(jar)
        and (source / "target/cp").exists()
    ):
        if source.exists():
            shutil.rmtree(source)
        source.mkdir()
        # Export tracked sources only. Ignore local caches and ignored files.
        with tempfile.TemporaryFile() as tmp:
            run("git", "-C", up, "archive", "--format=zip", "HEAD", "src", stdout=tmp)
            with zipfile.ZipFile(tmp) as z:
                z.extractall(source)
        shutil.copy("scripts/source.xml", source / "pom.xml")
        mvn(
            source,
            "package",
            "dependency:build-classpath",
            "-Dmdep.outputFile=target/cp",
        )
    if (pilot / "target").exists():
        shutil.rmtree(pilot / "target")
    mvn(
        pilot,
        "test-compile",
        "dependency:build-classpath",
        "-Dmdep.outputFile=target/cp",
    )
    resources = {}
    with zipfile.ZipFile(jar) as z:
        for f in git("ls-files", "src/main/resources").splitlines():
            key = f.removeprefix("src/main/resources/")
            resources[key] = sha(up / f)
            require(
                hashlib.sha256(z.read(key)).hexdigest() == resources[key],
                "resource mismatch " + key,
            )
    deps = {}
    for d in (pilot, source):
        for path in (d / "target/cp").read_text().strip().split(os.pathsep):
            p = Path(path).resolve()
            if p != jar.resolve():
                deps[p.name] = sha(p)
    require(
        Path((pilot / "target/cp").read_text().split(os.pathsep)[0]).resolve()
        == jar.resolve(),
        "classpath",
    )
    write(
        old,
        dict(
            inputs=inputs,
            jar=sha(jar),
            resources=resources,
            dependencies=deps,
            maven="3.9.9",
            pilotPom=sha(pilot / "pom.xml"),
            runtime=output("java", "-version", stderr=subprocess.STDOUT),
        ),
    )
    print("jar", sha(jar), file=sys.stderr)


def tests(agent=None):
    # HotSpot may omit frames for frequently thrown exceptions. Keep exact
    # failure-site checks in a separate JVM from the exception-heavy ray loops.
    sources = sorted((pilot / "src/test/java").glob("*Test.java"))
    traced = [path.stem for path in sources if "getStackTrace(" in path.read_text()]
    ordinary = [path.stem for path in sources if path.stem not in traced]
    # Each fork has its own 120 s budget. In both modes split whole classes
    # deterministically and append to the same freshly initialized JaCoCo file.
    forks = 3
    batches = [ordinary[i::forks] for i in range(forks)]
    reports = pilot / "target/surefire-reports"
    for report in reports.glob("TEST-*.xml"):
        report.unlink()
    seen = set()
    for selectors in [*batches, traced]:
        trace = selectors is traced
        require(selectors and not seen.intersection(selectors), "invalid test partition")
        flags = ("-XX:-OmitStackTraceInFastThrow",) if trace else ()
        mvn(
            pilot,
            "test",
            "-DfailIfNoTests=true",
            "-Dsurefire.timeout=120",
            "-Dtest=" + ",".join(selectors),
            "-DargLine=" + " ".join((*drawing_flags, *flags, agent or "")).strip(),
        )
        found = {report.stem[5:] for report in reports.glob("TEST-*.xml")}
        require(found == seen.union(selectors), "unexpected Surefire reports " +
                str(sorted(found ^ seen.union(selectors))))
        seen = found
    files = list(reports.glob("TEST-*.xml"))
    cases = [c for f in files for c in ET.parse(f).iter("testcase")]
    require(
        cases
        and all(
            not any(c.find(tag) is not None for tag in ("failure", "error", "skipped"))
            for c in cases
        ),
        "zero or skipped tests",
    )
    require(
        set(read("inventory/components.json")["pilot"]["tests"])
        <= {c.get("name") for c in cases},
        "orphan tests",
    )
    metrics.check_tests(cases)
    write(
        local / "junit.json",
        {
            "passed": sorted(c.get("classname") + "." + c.get("name") for c in cases),
            "skipped": 0,
            "jar": sha(jar),
        },
    )
    print("JUnit", len(cases))
    checks.contracts()
    require(
        read("contracts/request.jsonl") == read("contracts/request.json"),
        "runner example",
    )
    checks.transport()
    manifest = Path("validation/datasets/SHA256SUMS").read_text().splitlines()
    require(
        {line.split()[1] for line in manifest}
        >= {checks.spec, checks.facts, str(states.spec), str(states.facts)},
        "missing checksums",
    )
    for line in manifest:
        digest, file = line.split()
        require(sha(file) == digest, "input checksum " + file)
    return checks.capture(agent)


def rules():
    import yaml

    for document in [
        Path("README.md"),
        *Path("docs").glob("*.md"),
        Path("contracts/README.md"),
    ]:
        for link in re.findall(r"\]\(([^)]+)\)", document.read_text()):
            if "://" not in link and (".md" in link or link.startswith("../")):
                require(
                    (document.parent / link.split("#")[0]).exists(),
                    "broken link " + link,
                )
    for path in [
        Path("inventory/generated.json"),
        Path("inventory/coverage.md"),
        checks.baseline,
        states.baseline,
        local / "build.json",
    ]:
        data = path.read_text()
        require(
            str(root) not in data
            and not re.search(
                r"/(?:home|Users|tmp)/|20\d\d-\d\d-\d\dT\d\d:|BEGIN [A-Z ]*PRIVATE KEY|gh[pousr]_[A-Za-z0-9]{36}",
                data,
            ),
            "machine-specific or sensitive output " + str(path),
        )
    names = set()
    for path in Path(".agents/skills").glob("*/SKILL.md"):
        start, header, body = path.read_text().split("---\n", 2)
        meta = yaml.safe_load(header)
        name = meta["name"]
        require(
            not start
            and name == path.parent.name
            and meta["description"]
            and name not in names,
            name,
        )
        names.add(name)
        cmds = re.findall(r"python3 scripts/project.py ([\w-]+)", body)
        require(cmds and set(cmds) <= set(commands), name)
        for ref in re.findall(
            r"(?:docs|inventory|validation|contracts|benchmarks|upstream|reports|scripts)/[\w./-]+",
            body,
        ):
            require(Path(ref.rstrip(".")).exists(), ref)
    brief = (
        Path("docs/project-brief.md")
        .read_text()
        .split("## 4. Create")[1]
        .split("Validate skill")[0]
    )
    require(
        len(names) == 11 and names == set(re.findall(r"\| `([a-z-]+)` \|", brief)),
        "skill names",
    )
    require(
        output(sys.executable, "scripts/project.py", "status").find("CLOSED") >= 0,
        "gate",
    )
    gate = subprocess.run(
        [sys.executable, "scripts/project.py", "port-component"], capture_output=True
    )
    require(gate.returncode == 3 and b"CLOSED" in gate.stdout, "gate bypass")
    files = output(
        "git", "ls-files", "--cached", "--others", "--exclude-standard"
    ).splitlines()
    require(
        not any(f.endswith((".rs", "Cargo.toml", "Cargo.lock")) for f in files),
        "Rust blocked",
    )
    print("11 skills, closed gate and phase rules passed")


def coverage_summary(report, summary):
    """Report callable overlap only for the matching inventory and test map."""
    for key, path in [
        ("inventory", "inventory/generated.json"),
        ("tests", "inventory/test-api.json"),
        ("classification", "scripts/scope.py"),
    ]:
        require(report[key] == sha(path), "stale coverage " + key)
    require(report["pin"] == lock["sha"], "different coverage pin")
    groups = report["groups"].values()
    fields = ("declarations", "public", "explicit", "entered", "both")
    counts = {field: sum(g[field] for g in groups) for field in fields}
    require(counts["declarations"] == summary["public"], "public inventory")
    total = counts["public"]
    require(total > 0, "empty coverage")
    for g in groups:
        require(all(type(g[k]) is int for k in fields), "invalid coverage counts")
        require(0 <= g["both"] <= min(g["explicit"], g["entered"]), "invalid overlap")
        union = g["explicit"] + g["entered"] - g["both"]
        require(union <= g["public"] <= g["declarations"], "invalid coverage union")
    return "Public methods and constructors | " + " | ".join(
        f"{key} {counts[key]:,}/{total:,} ({counts[key] / total:.1%})"
        for key in ("explicit", "entered", "both")
    )


def status():
    print(
        "Java Reference Validation 1.0 in progress | Rust CLOSED | comprehensive coverage and independent sign-off missing"
    )
    try:
        summary = read("inventory/generated.json")["summary"]
        try:
            print(coverage_summary(read("reports/scope.json"), summary))
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            print("Matching coverage report unavailable")
        print(summary)
        for issue in read("validation/deviations/open.json"):
            print(issue["id"], issue["status"], issue["test"])
        print(
            len(read(states.spec)["cases"]),
            "state traces",
            len(read(states.facts)["facts"]),
            "state assertions",
            len(read(states.facts)["identities"]),
            "identity checks",
        )
        print(
            len(read(checks.spec)),
            "cases",
            len(read(checks.facts)),
            "facts",
            len(read("validation/deviations/open.json")),
            "open discrepancies",
        )
    except (OSError, ValueError, KeyError, TypeError):
        print("Evidence unavailable")
    print(
        "Next: review pending discrepancies, expand domain evidence and validate release corpora"
    )


def benchmark():
    w = read("benchmarks/workload.json")
    result = loads(
        output(
            *java(
                "Bench",
                *[str(w[k]) for k in ["smiles", "warmup", "iterations", "records"]]
            ),
            timeout=120
        )
    )
    require(
        result["idcode"] == read(checks.baseline)[0]["result"]["idcode"]
        and len(result["ns"]) == w["iterations"],
        "benchmark",
    )
    write(
        local / "benchmark.json",
        dict(
            workload=w,
            result=result,
            platform=platform.platform(),
            cpu=platform.machine(),
            workers=1,
            build=read(local / "build.json"),
        ),
    )
    print(result)


def upstream(ref):
    import scan

    scan.compare(ref)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=commands)
    parser.add_argument("--local", help="upstream Git revision for offline comparison")
    args = parser.parse_args()
    cmd = args.command
    if cmd == "status":
        return status()
    if cmd == "port-component":
        status()
        sys.exit(3)
    local.mkdir(parents=True, exist_ok=True)
    if cmd == "setup":
        if not (up / ".git").exists():
            run("git", "submodule", "update", "--init")
        maven.install()
        if not env.exists():
            venv.create(env.parent.parent, with_pip=True)
        run(
            env,
            "-m",
            "pip",
            "install",
            "--disable-pip-version-check",
            "-q",
            "-r",
            "scripts/requirements.txt",
        )
        cmd = "build-java"
    if cmd == "upstream-check":
        return upstream(args.local)
    if sys.prefix != str(env.parent.parent.absolute()) and env.exists():
        os.execv(env, [str(env), "scripts/project.py", cmd])
    if cmd == "doctor":
        return doctor()
    import run_evidence
    import fcntl

    # Maven recreates the pilot target. Serialize commands sharing this workspace.
    guard = (local / "project.lock").open("a")
    fcntl.flock(guard, fcntl.LOCK_EX)

    if cmd == "evidence-java":
        run_evidence.invalidate(cmd)
        doctor()
        rules()
        return run_evidence.collect()
    measured = cmd in run_evidence.outputs
    if measured:
        run_evidence.invalidate(cmd)
    build()
    if measured:
        start = run_evidence.binding()
    if cmd == "population-java":
        import populations

        populations.capture()
        run(sys.executable, "scripts/test_population_replay.py", "--captures", str(local))
    if cmd == "ensemble-java":
        import ensembles

        ensembles.capture()
    if cmd == "history-java":
        import history

        history.reproduce(mvn)
    if cmd == "runner":
        os.execvp("java", java("Runner"))
    if cmd == "inventory":
        catalog.generate(False)
    if cmd == "benchmark-java":
        benchmark()
    if cmd == "reference-candidate":
        checks.capture()
    if cmd == "mutation-java":
        import mutations

        mutations.test()
        mutations.domains()
    if cmd == "coverage-java":
        tests(metrics.instrument())
        metrics.report()
    if cmd in ("test-java", "verify"):
        rows, a, first = tests()
        if cmd == "verify":
            import challenge

            challenge.check()
            _, b, second = checks.capture()
            states.compare(first, second)
            states.compare(
                [loads(line) for line in states.baseline.read_text().splitlines()],
                first,
            )
            states.controls(first)
            checks.compare(rows, a, b)
            checks.compare(rows, read(checks.baseline), a)
            checks.controls(rows, a)
            run(
                "java",
                "-ea",
                "-cp",
                jar,
                "validation/regression/HistoryProbe.java",
                stdout=subprocess.PIPE,
                timeout=30,
            )
            run("java", "-cp", jar, "validation/regression/Refute.java", timeout=30)
            print("Reproduced both graph cache discrepancies (pending review)")
            # A clean checkout has no prior scan. Exercise the offline path
            # without replacing an existing remote comparison.
            if not (local / "upstream.json").exists():
                upstream("HEAD")
                require(
                    read(local / "upstream.json")["changes"] == [],
                    "pin self-comparison",
                )
            rules()
            import review

            review.check()
            run(sys.executable, "scripts/test_status.py")
            run(sys.executable, "scripts/test_validation_progress.py")
            run(sys.executable, "scripts/test_population_replay.py")
            run(sys.executable, "scripts/test_two_rotors.py")
            run(sys.executable, "scripts/test_handed_conformers.py")
            run(sys.executable, "scripts/test_labelled_trees.py")
            run(sys.executable, "scripts/test_inverse_effect.py")
            run(sys.executable, "scripts/test_torsion_pairs.py")
            run(sys.executable, "scripts/test_return_depth.py")
            run(sys.executable, "scripts/test_three_rotors.py")
            run(sys.executable, "scripts/test_audit_three_rotors.py")
            run(sys.executable, "scripts/test_three_paths.py")
            run(sys.executable, "scripts/test_four_rotor_audit.py")
            run(sys.executable, "scripts/test_nci_round_trip.py")
            run(sys.executable, "scripts/test_rotor_transitions.py")
            run(sys.executable, "scripts/test_flexible_moves.py")
            run(sys.executable, "scripts/test_ccd_nitro.py")
            run(sys.executable, "scripts/test_audit_return_depth.py")
            run(sys.executable, "scripts/test_depth_archive.py")
            run(sys.executable, "scripts/depth_archive.py")
            run(sys.executable, "scripts/test_return_stops.py")
            run("java", "-Xmx128m", "validation/differential/TorsionDrawAudit.java", timeout=60)
            run(sys.executable, "scripts/test_movement_reports.py")
            run(sys.executable, "scripts/test_release.py")
            run(sys.executable, "scripts/test_candidate.py")
            run(sys.executable, "scripts/test_review_merges.py")
            run(sys.executable, "scripts/test_record_bench.py")
            run(sys.executable, "scripts/test_domain_bench.py")
            run(sys.executable, "scripts/test_bridges.py")
            run(sys.executable, "scripts/test_analyze_ties.py")
            run(sys.executable, "scripts/test_bridge_corpus.py")
            run(sys.executable, "scripts/test_bridge_decode.py")
            run(sys.executable, "scripts/test_child_sessions.py")
            run(sys.executable, "scripts/test_cycle_inventory.py")
            run(sys.executable, "scripts/test_leaf_behavior.py")
            run(sys.executable, "scripts/test_method_panel.py")
            run(sys.executable, "scripts/test_isolated_windows.py")
            run(sys.executable, "scripts/test_method_windows.py")
            run(sys.executable, "scripts/test_opposite_paths.py")
            run(sys.executable, "scripts/test_pose_paths.py")
            run(sys.executable, "scripts/test_pose_search.py")
            run(sys.executable, "scripts/test_redock.py")
            run(sys.executable, "scripts/test_line_dock_compare.py")
            run(sys.executable, "scripts/test_ion_paths.py")
            run(sys.executable, "scripts/test_ion_rates.py")
            run(sys.executable, "scripts/test_pose_accuracy.py")
            run(sys.executable, "scripts/test_vdw_grid.py")
            run(sys.executable, "scripts/test_halogen_paths.py")
            run(sys.executable, "scripts/test_inverse_paths.py")
            run(sys.executable, "scripts/test_arm_identity.py")
            run(sys.executable, "scripts/test_outside_groups.py")
            run(sys.executable, "scripts/test_pending_groups.py")
            run(sys.executable, "scripts/test_som_scoring.py")
            run(sys.executable, "scripts/test_group_order.py")
            run(sys.executable, "scripts/test_line_sweep.py")
            run(sys.executable, "scripts/test_torsion_cycle.py")
            run(sys.executable, "scripts/test_line_trial.py")
            run(sys.executable, "scripts/test_fit_panel.py")
            run(sys.executable, "scripts/test_receivers.py")
            run(sys.executable, "scripts/test_call_windows.py")
            run(sys.executable, "scripts/test_number_grid.py")
            run(sys.executable, "scripts/test_alkene_traces.py")
            run(sys.executable, "scripts/test_unmapped_audit.py")
            run(sys.executable, "scripts/test_inventory.py")
            run(sys.executable, "scripts/test_maven.py")
            catalog.generate(True)
    if measured:
        run_evidence.finish(cmd, start)
    if cmd == "verify":
        print("verify passed")


if __name__ == "__main__":
    try:
        main()
    except (
        ValueError,
        OSError,
        subprocess.CalledProcessError,
        subprocess.TimeoutExpired,
    ) as err:
        sys.exit("project check failed: " + str(err))
