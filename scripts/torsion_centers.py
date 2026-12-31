"""Compare integer and half-step bin grids to independent peak locations descriptively."""

from collections import defaultdict
import json
import math
from pathlib import Path
from statistics import median
from common import require, sha

ROOT = Path("upstream/openchemlib/src/main/resources/resources/cod")


def errors(histogram, peak):
    width = len(histogram)
    period = 5 * width

    def axis(f):
        return math.fsum(w * f(2 * math.pi * i / width) for i, w in enumerate(histogram))

    a, b = axis(math.cos), axis(math.sin)
    require(math.hypot(a, b) > 1e-10, "indeterminate direction")
    deg = math.atan2(b, a) * period / (2 * math.pi)
    return [abs(math.remainder(deg + offset - peak, period)) for offset in (0.0, 2.5)]


def compare():
    inputs = {k: ROOT / f"torsion{k}.txt" for k in ("ID", "Bins", "Angle")}
    ids, bins, peaks = [p.read_text().splitlines() for p in inputs.values()]
    known = set(ids)
    require(len(known) == len(ids) == 7382, "inventory")
    groups = defaultdict(list)
    for key, raw, peak in zip(ids, bins, peaks, strict=True):
        h = list(map(int, raw.split(",")))
        if len(h) not in (36, 72) or "," in peak:
            continue
        a, b = (">", "<") if len(h) == 72 else ("+", "-")
        require(key[-1] in (a, b), "symmetry")
        err = errors(h, int(peak))
        groups[f"{5*len(h)}-all"].append(err)
        if key.endswith(a) and key[:-1] + b not in known:
            groups[f"{5*len(h)}-inverseAbsent"].append(err)
    summary = {}
    for label, group in groups.items():
        first, second = zip(*group, strict=True)
        summary[label] = dict(records=len(group), integer=median(first), halfStep=median(second))
    return dict(
        checker=sha(__file__),
        resources={k: sha(v) for k, v in inputs.items()},
        medianAbsoluteDegrees=summary,
    )


if __name__ == "__main__":
    print(json.dumps(compare(), sort_keys=True, indent=2))
