"""Warmed Java domain benchmarks. See docs/domain-benchmarks.md."""

import argparse
import hashlib
import itertools
import math
import os
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

from common import dump, jar, loads, local, lock, output, read, require, run, sha, write

PLAN = Path("benchmarks/domains.json")
JAVA = Path("benchmarks/DomainBench.java")
GSON = Path(".cache/m2/com/google/code/gson/gson/2.11.0/gson-2.11.0.jar")
OPTIONS = ["-ea", "-Xbatch", "-Xms128m", "-Xmx512m", "-XX:ActiveProcessorCount=2", "-XX:+UseG1GC"]


def digest(obj):
    return hashlib.sha256(dump(obj).encode()).hexdigest()


def water_energy_gradient(p):
    """Independent MMFF94 water model in kcal/mol. See docs/mmff-inputs.md."""
    a, b = ([p[k + i] - p[i] for i in range(3)] for k in (3, 6))
    r, s = math.hypot(*a), math.hypot(*b)
    angle = math.acos(sum(x * y for x, y in zip(a, b)) / (r * s))
    u = angle - math.radians(103.978)
    stretch = sum(7.880 * (x * x / 2 - x**3 + 7*x**4 / 6) for x in (r - .969, s - .969))
    bend = .658 * u * u / 2 * (1 - .006981317 * math.degrees(u))
    energy = 143.9325 * (stretch + bend + .210 * u * (r + s - 1.938))
    angular = (.658 * u * (1 - 1.5 * .006981317 * math.degrees(u))
               + .210 * (r + s - 1.938))

    def partial(length, v, w):
        x = length - .969
        radial = 7.880 * (x - 3*x * x + 14 * x**3 / 3) + .210 * u
        return [143.9325 * (radial * i + angular * (math.cos(angle) * i - j)
                            / (length * math.sin(angle))) for i, j in zip(v, w)]

    e1, e2 = [x / r for x in a], [x / s for x in b]
    h1, h2 = partial(r, e1, e2), partial(s, e2, e1)
    return energy, [-i - j for i, j in zip(h1, h2)] + h1 + h2


def water_oracle(points):
    """Energy and nine unscaled Cartesian derivatives from the chain rule."""
    require(isinstance(points, list) and len(points) == 8, "water panel")
    results = []
    for p in points:
        require(isinstance(p, list) and len(p) == 9 and all(
            type(x) in (float, int) and math.isfinite(x) for x in p), "water input")
        energy, gradient = water_energy_gradient(p)
        # The optimizer scales by 0.1 throughout this panel.
        require(max(map(abs, gradient)) < 95, "outside small-gradient branch")
        results.append([round(energy * 1e11), *(round(g * 1e8) for g in gradient)])
    require(len({tuple(p) for p in points}) == 8, "duplicate water geometry")
    return results


def workload():
    plan = read(PLAN)
    require(plan["protocol"] == "domain-bench-v5" and plan["pin"] == lock["sha"], "plan pin")
    require(plan["workers"] == [1, 2] and plan["forks"] >= 3, "fork/worker plan")
    ops = plan["operationsPerWorkerBatch"]
    require(set(ops) == {"ffp512", "carbonyl", "rigidFit", "stereo", "mmffWater", "isotopeEdit"}, "missing domain")
    require(dump(plan["waterExpected"]) == dump(water_oracle(plan["waterAngstrom"])),
            "water oracle mismatch")
    require(plan["alcohols"] == ["OCCCC", "OC(C)CC", "OCC(C)C", "OC(C)(C)C"], "alcohol panel")
    # The two methyls of isobutanol and the three methyls of tert-butanol are equivalent.
    orbits = [*range(11), 10, 11, 12, 12, 12]
    require(dump(plan["isotopeOrbits"]) == dump(orbits), "isotope orbits")
    require(ops["isotopeEdit"] % 16 == 0, "partial isotope panel")
    pairs = plan["stereoPairs"]
    require(len(pairs) == 8 and all(isinstance(p, list) and len(p) == 2 for p in pairs)
            and len({s for p in pairs for s in p}) == 16, "stereo pairs")
    require(ops["stereo"] % 16 == 0, "partial stereo panel")
    require(len(plan["molecules"]) == 8 and len(plan["rigidReferenceAngstrom"]) == 6, "corpus")
    for count in ops.values():
        require(type(count) is int and count > 0 and count % 8 == 0, "partial batch")
    require(min(plan["warmupMs"], plan["measureMs"]) >= 500 and plan["minBatches"] >= 10,
            "short measurement")
    return plan


def provenance():
    build = read(local / "build.json")
    require(build["inputs"]["pin"] == lock and build["jar"] == sha(jar), "stale OCL jar")
    require(build["inputs"]["recipe"] == sha("scripts/source.xml"), "build recipe")
    require(build["dependencies"][GSON.name] == sha(GSON), "Gson digest")
    return {
        "sourceSha256": {str(p): sha(p) for p in (PLAN, JAVA, Path("scripts/domain_bench.py"),
                                                  Path("scripts/common.py"))},
        "jarSha256": build["jar"],
        "gsonSha256": sha(GSON),
        "resourcesSha256": digest(build["resources"]),
        "buildInputs": build["inputs"],
        "jvmOptions": OPTIONS,
    }


def environment():
    cpu = Path("/proc/cpuinfo").read_text().splitlines()
    gov = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor")
    return {
        "platform": platform.platform(),
        "python": platform.python_version(),
        "jvm": output("java", "-version", stderr=subprocess.STDOUT),
        "cpu": next((s.split(":", 1)[1].strip() for s in cpu if s.startswith("model name")),
                    platform.machine()),
        "governor": gov.read_text().strip() if gov.exists() else None,
        "affinity": sorted(os.sched_getaffinity(0)),
        "memTotal": Path("/proc/meminfo").read_text().splitlines()[0],
        "loadAverage": os.getloadavg(),
        "commit": output("git", "rev-parse", "HEAD"),
        "dirty": bool(output("git", "status", "--porcelain", "--", PLAN, JAVA,
                             "scripts/domain_bench.py", "scripts/common.py")),
        "utc": datetime.now(timezone.utc).isoformat(),
    }


def order(plan):
    # Interleave domains and alternate worker order to reduce ordering bias.
    domains = sorted(plan["operationsPerWorkerBatch"])
    for fork in range(plan["forks"]):
        rotated = domains[fork % len(domains):] + domains[:fork % len(domains)]
        for index, domain in enumerate(rotated):
            workers = plan["workers"]
            for w in workers[::-1] if (fork + index) % 2 else workers:
                yield fork, domain, w


def check_environment(env):
    expected = set("platform python jvm cpu governor affinity memTotal loadAverage commit dirty utc".split())
    require(isinstance(env, dict) and set(env) == expected, "environment fields")
    for field in ("platform", "python", "jvm", "cpu", "memTotal", "utc"):
        require(isinstance(env[field], str) and env[field].strip(), "missing " + field)
    require(env["governor"] is None or isinstance(env["governor"], str), "governor")
    require(type(env["dirty"]) is bool and isinstance(env["commit"], str)
            and re.fullmatch("[0-9a-f]{40}", env["commit"]), "revision")
    require(datetime.fromisoformat(env["utc"]).utcoffset() == timezone.utc.utcoffset(None),
            "missing UTC offset")
    cores = env["affinity"]
    require(isinstance(cores, list) and cores and all(type(i) is int and i >= 0 for i in cores)
            and cores == sorted(set(cores)), "affinity")
    load = env["loadAverage"]
    require(isinstance(load, (list, tuple)) and len(load) == 3
            and all(type(x) in (int, float) and math.isfinite(x) and x >= 0 for x in load),
            "load averages")


def check_wall(rows, wall):
    require(type(wall) is int and wall >= sum(row["processNs"] for row in rows),
            "impossible overall timing")


def check_collectors(collectors):
    require(isinstance(collectors, list) and collectors, "missing GC observations")
    names = set()
    for gc in collectors:
        require(isinstance(gc, dict) and set(gc) == {"name", "collections", "ms"}, "GC fields")
        name = gc["name"]
        require(isinstance(name, str) and name.strip() and name not in names, "collector")
        names.add(name)
        # MXBean reports -1 when a count or time is undefined.
        for field in ("collections", "ms"):
            require(type(gc[field]) is int and gc[field] >= -1, "GC " + field)


def check_oracles(plan, rows, keys):
    # Gson serializes each position of double[][] with a decimal point for these inputs.
    expected = {
        "carbonyl": digest([m["carbonyl"] for m in plan["molecules"]]),
        "rigidFit": digest([[float(x) for x in v] for v in plan["rigidReferenceAngstrom"]]),
        "ffp512": keys,
        "isotopeEdit": digest(plan["isotopeOrbits"]),
        "mmffWater": digest(plan["waterExpected"]),
        "stereo": digest([i // 2 for i in range(16)]),
    }
    for row in rows:
        require(row["oracleSha256"] == expected[row["domain"]], "unexpected oracle")


def summarize(plan, rows):
    groups = {}
    checksums = {}
    require(isinstance(rows, list), "missing benchmark runs")
    for (fork, domain, w), row in zip(order(plan), rows, strict=True):
        fields = set("fork domain workers operationsPerBatch warmupNs measuredNs peakRssKiB "
                     "preflightNs processNs oracleSha256".split())
        domain_plan = plan["protocol"] == "domain-bench-v5"
        fields.add("gc" if domain_plan else "uptimeMs")
        require(isinstance(row, dict) and set(row) == fields, "run fields")
        for field in ("fork", "workers", "operationsPerBatch", "peakRssKiB", "preflightNs", "processNs"):
            require(type(row[field]) is int and row[field] >= (0 if field == "fork" else 1), "invalid " + field)
        if domain_plan:
            check_collectors(row["gc"])
        require((fork, domain, w) == (row["fork"], row["domain"], row["workers"]), "fork order")
        count = row["operationsPerBatch"]
        require(count == plan["operationsPerWorkerBatch"][domain] * w, "batch count")
        oracle = row["oracleSha256"]
        require(isinstance(oracle, str) and re.fullmatch("[0-9a-f]{64}", oracle)
                and checksums.setdefault(domain, oracle) == oracle, "oracle mismatch")
        for key, duration in [("warmupNs", "warmupMs"), ("measuredNs", "measureMs")]:
            ns = row[key]
            require(isinstance(ns, list) and len(ns) >= plan["minBatches"] and all(type(t) is int and t > 0 for t in ns)
                    and sum(ns) >= plan[duration] * 1_000_000, "incomplete " + key)
        duration = row["preflightNs"] + sum(row["warmupNs"]) + sum(row["measuredNs"])
        require(row["processNs"] >= duration, "impossible fork timing")
        groups.setdefault((domain, w), []).append(row)

    summaries = {}
    for (domain, w), group in groups.items():
        batches = sorted(itertools.chain.from_iterable(r["measuredNs"] for r in group))
        rates = [r["operationsPerBatch"] * 1e9 * len(r["measuredNs"]) / sum(r["measuredNs"])
                 for r in group]
        mid = statistics.median(rates)
        # Early/late batch times are correlated. Keep all samples and flag drift.
        drift = []
        for row in group:
            times = row["measuredNs"]
            third = len(times) // 3
            drift.append(statistics.median(times[-third:]) / statistics.median(times[:third]))
        result = {
            "lateOverEarlyBatchNs": drift,
            "forkOpsPerSec": rates,
            "medianOpsPerSec": mid,
            "madOpsPerSec": statistics.median(abs(r - mid) for r in rates),
            "volatile": max(rates) / min(rates) > 1.25 or any(
                not 0.8 <= ratio <= 1.25 for ratio in drift
            ),
            "minOpsPerSec": min(rates),
            "maxOpsPerSec": max(rates),
            "peakRssKiB": max(r["peakRssKiB"] for r in group),
            "batchNs": {f"p{p}": batches[math.ceil(len(batches) * p / 100) - 1]
                        for p in (50, 95, 99)},
        }
        summaries.setdefault(domain, {})[str(w)] = result
    for summary in summaries.values():
        summary["scale2over1"] = summary["2"]["medianOpsPerSec"] / summary["1"]["medianOpsPerSec"]
    return summaries


def measure(plan, provenance_data):
    require(sys.platform.startswith("linux"), "requires Linux /proc")
    require(not any(os.environ.get(k) for k in ("JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS",
                                               "JDK_JAVA_OPTIONS", "JDK_JAVAC_OPTIONS")),
            "unset JVM/compiler option overrides for benchmarking")
    start = time.monotonic_ns()
    result = {"environment": environment(), "plan": plan, "provenance": provenance_data, "runs": []}
    with tempfile.TemporaryDirectory(dir=local) as tmp:
        cp = os.pathsep.join(map(str, [tmp, jar, GSON]))
        run("javac", "-encoding", "UTF-8", "-cp", cp, "-d", tmp, JAVA, timeout=30)
        for fork, domain, workers in order(plan):
            print(f"Fork {fork + 1}  {domain}  workers={workers}", flush=True)
            then = time.monotonic_ns()
            raw = output("java", *OPTIONS, "-cp", cp, "DomainBench", PLAN, domain,
                         str(workers), timeout=45)
            elapsed = time.monotonic_ns() - then
            result["runs"].append(dict(loads(raw), fork=fork, processNs=elapsed))
    result["wallNs"] = time.monotonic_ns() - start
    result["summary"] = summarize(plan, result["runs"])
    require(provenance() == provenance_data, "inputs changed during run")
    return result


def checked_result(report, plan, binding):
    require(isinstance(report, dict) and set(report) == {"sha256", "result"}, "report fields")
    result = report["result"]
    require(isinstance(result, dict) and set(result) == set(
        "plan provenance runs environment summary wallNs".split()), "result fields")
    require(report["sha256"] == digest(result), "report checksum")
    require(dump(result["plan"]) == dump(plan) and dump(result["provenance"]) == dump(binding),
            "stale report")
    check_environment(result["environment"])
    return result


def verify(report):
    result = checked_result(report, workload(), provenance())
    rows = result["runs"]
    summary = summarize(result["plan"], rows)
    check_wall(rows, result["wallNs"])
    require(dump(result["summary"]) == dump(summary), "summary mismatch")
    keys = output("java", *OPTIONS, "-cp", os.pathsep.join(map(str, [jar, GSON])),
                  JAVA, PLAN, "verify-keys", timeout=60)
    check_oracles(result["plan"], rows, keys)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", type=Path, help="verify an existing local report")
    args = parser.parse_args()
    run(sys.executable, "scripts/project.py", "doctor", timeout=60)
    path = args.check
    if path is None:
        result = measure(workload(), provenance())
        path = Path(tempfile.mkdtemp(prefix="domain-bench-", dir=local)) / "report.json"
        write(path, {"result": result, "sha256": digest(result)})
    result = verify(read(path))
    for name, data in result["summary"].items():
        if any(data[w]["volatile"] for w in ("1", "2")):
            print(f"Warning: high fork spread or time drift for {name}.")
        print(f'{name}  {data["1"]["medianOpsPerSec"]:.1f} / '
              f'{data["2"]["medianOpsPerSec"]:.1f} ops/s (1 / 2 workers)  '
              f'{data["scale2over1"]:.2f}x')
    print(f'{result["wallNs"] / 1e9:.1f}s  {path}')


if __name__ == "__main__":
    main()
