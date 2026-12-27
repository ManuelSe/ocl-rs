"""Measure cached file transfer, in-memory conversion and their combination."""
import argparse
import hashlib
import os
import sys
import tempfile
import time
from pathlib import Path

import domain_bench as bench
from common import jar, loads, local, lock, output, read, require, run, sha, write

plan_path = Path("benchmarks/records.json")
source = Path("benchmarks/RecordBench.java")
fixtures = Path("validation/specs/pilot.json")
observations = Path("validation/reference/provisional.json")
files = (source, plan_path, fixtures, observations, Path("scripts/record_bench.py"))


def corpus(plan):
    require(plan["protocol"] == "records-v1" and plan["pin"] == lock["sha"], "plan pin")
    require(plan["workers"] == [1, 2] and plan["forks"] == 3, "workers or forks")
    require(plan["warmupMs"] >= 1200 and plan["measureMs"] >= 800
            and plan["minBatches"] >= 12, "short measurement")
    counts = plan["operationsPerWorkerBatch"]
    require(counts == dict(batch=512, copy=512, memory=512), "batch sizes")
    ids = plan["ids"]
    require(len(ids) == len(set(ids)) == 8, "record selection")
    requests = [item["request"] for item in read(fixtures)]
    records = read(observations)
    inputs = {row["id"]: row for row in requests}
    codes = {row["id"]: row for row in records}
    require(len(inputs) == len(requests) and len(codes) == len(records), "duplicate ID")
    data, expected = [], []
    for index in range(counts["batch"]):
        name = ids[index % len(ids)]
        src, row = inputs[name], codes[name]
        require(src["op"] == row["op"] == "inspect" and src["input"]["format"] == "smiles"
                and not src["options"] and row["reference"]["sha"] == lock["sha"]
                and row["status"] == "ok", "unexpected pilot case " + name)
        for out, value in ((data, src["input"]["value"]), (expected, row["result"]["idcode"])):
            require(value and not set("\t\r\n").intersection(name + value), "invalid TSV field")
            out.append(f"{index}-{name}\t{value}\n")
    return "".join(data).encode(), "".join(expected).encode()


def provenance():
    data = bench.provenance()
    data["sourceSha256"].update({str(p): sha(p) for p in files})
    return data


def summarize(plan, rows, wall):
    data, codes = corpus(plan)
    summary = bench.summarize(plan, rows)
    for row in rows:
        want = data if row["domain"] == "copy" else codes
        require(row["oracleSha256"] == hashlib.sha256(want).hexdigest(), "record checksum")
        for field in ("peakRssKiB", "uptimeMs", "processNs", "preflightNs"):
            require(type(row[field]) is int and row[field] > 0, "invalid " + field)
        duration = sum(row["warmupNs"]) + sum(row["measuredNs"]) + row["preflightNs"]
        require(duration <= row["processNs"], "impossible fork timing")
    require(type(wall) is int and wall >= sum(row["processNs"] for row in rows),
            "impossible overall timing")
    return summary


def verify(report):
    result = report["result"]
    require(report["sha256"] == bench.digest(result), "report checksum")
    require(result["plan"] == read(plan_path) and result["provenance"] == provenance(),
            "stale record benchmark")
    require(result["summary"] == summarize(result["plan"], result["runs"], result["wallNs"]),
            "summary mismatch")
    return result


def measure():
    require(sys.platform.startswith("linux"), "Linux /proc required")
    require(not any(os.environ.get(k) for k in ("JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS",
                "JDK_JAVA_OPTIONS", "JDK_JAVAC_OPTIONS")), "ambient Java options")
    plan, binding = read(plan_path), provenance()
    data, codes = corpus(plan)
    env = bench.environment()
    env["dirty"] |= bool(output("git", "status", "--porcelain", "--", *files))
    start = time.monotonic_ns()
    rows = []
    with tempfile.TemporaryDirectory(dir=local) as tmp:
        cp = os.pathsep.join(map(str, [tmp, jar, bench.GSON]))
        run("javac", "-encoding", "UTF-8", "-cp", cp, "-d", tmp, bench.JAVA, source, timeout=45)
        Path(tmp, "input.tsv").write_bytes(data)
        Path(tmp, "codes.tsv").write_bytes(codes)
        for fork, domain, workers in bench.order(plan):
            print(f"Fork {fork + 1}  {domain}  workers={workers}", flush=True)
            before = time.monotonic_ns()
            raw = output("java", *bench.OPTIONS, "-cp", cp, "RecordBench", plan_path,
                         domain, str(workers), tmp, timeout=60)
            elapsed = time.monotonic_ns() - before
            rows.append(dict(loads(raw), fork=fork, processNs=elapsed))
    wall = time.monotonic_ns() - start
    summary = summarize(plan, rows, wall)
    result = dict(plan=plan, provenance=binding, environment=env,
                  runs=rows, wallNs=wall, summary=summary)
    return dict(result=result, sha256=bench.digest(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", type=Path)
    path = parser.parse_args().check
    run(sys.executable, "scripts/project.py", "doctor", timeout=60)
    if not path:
        report = measure()
        verify(report)
        path = Path(tempfile.mkdtemp(prefix="record-bench-", dir=local)) / "report.json"
        write(path, report)
    result = verify(read(path))
    for name, item in result["summary"].items():
        for workers in ("1", "2"):
            group = item[workers]
            print(name, workers, round(group["medianOpsPerSec"]), "records/s",
                  "variable" if group["volatile"] else "")
    print(path)
