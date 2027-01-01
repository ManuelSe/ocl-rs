"""Recount every fork and schedule before summarizing paired ion rates."""

from collections import defaultdict
import json
from math import ceil
from pathlib import Path
from statistics import median
import sys

from ion_bench import BUILDS, PLAN, digest, manifest, require, runs


def parse(plan, w, jobs, rows):
    for n, p, b in jobs:
        rates = []
        latency = []
        for j in range(-plan["warmups"], plan["samples"]):
            fields = next(rows, "").split(",")
            require(fields[:4] == [str(n), p, str(b), str(j)], "schedule")
            wall, *threads = map(int, fields[4:])
            require(
                len(threads) == w and 0 < min(threads) <= max(threads) <= wall, "worker duration"
            )
            if j >= 0:
                rates.append(w * b * 1e9 / wall)
                latency.append(wall / 1e6)
        yield n, p, median(rates), latency
    require(next(rows, None) is None, "extra rows")


def recount(folder):
    meta = json.loads((folder / "meta.json").read_bytes())
    plan = json.loads(PLAN.read_bytes())
    require(meta["builds"] == BUILDS and meta["source"] == manifest(), "binding")
    expected = {}
    rates = defaultdict(list)
    latency = defaultdict(list)
    rss = defaultdict(list)
    for tag, w, name, jobs in runs(plan):
        data = folder / (tag + ".csv")
        memory = folder / (tag + ".rss")
        for path in (data, memory):
            expected[path.name] = digest(path)
        value = int(memory.read_text())
        require(value > 0, "rss")
        rss[f"{w}-{name}"].append(value)
        for n, p, rate, ms in parse(plan, w, jobs, iter(data.read_text().splitlines())):
            key = f"{n}-{p}-{w}-{name}"
            rates[key].append(rate)
            latency[key].extend(ms)
    require(meta["files"] == expected, "digest")
    out = {}
    for key, values in rates.items():
        require(len(values) == plan["forks"], "forks")
        mid = median(values)
        times = sorted(latency[key])
        out[key] = dict(
            rate=mid,
            mad=median(abs(x - mid) for x in values),
            forks=values,
            p95ms=times[ceil(0.95 * len(times)) - 1],
        )
    return dict(meta=digest(folder / "meta.json"), rssKiB=rss, measurements=out)


if __name__ == "__main__":
    print(json.dumps(recount(Path(sys.argv[1])), indent=2, sort_keys=True, allow_nan=False))
