"""Check translated axes against integral grids and decimal powers of ten."""

from collections import Counter
from decimal import Decimal, localcontext
from hashlib import sha256
import json
import math
from pathlib import Path
import sys


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def check(raw, repaired):
    counts = Counter()
    missed = 0
    for line in raw.decode().splitlines():
        name, a, b, *items = line.split()
        counts[name] += 1
        if name in {"linear", "log"}:
            continue
        low, high = float(a), float(b)
        ticks = [list(map(float, item.split(","))) for item in items]
        values = [x[1] for x in ticks]
        require(values == sorted(set(values)), line)
        if name in {"positive", "negative"}:
            expected = list(range(int(low) + (low > 0), int(high)))
            missed += values != expected
            if not repaired:
                expected = [x for x in expected if x >= -(2**31)]
            require(values == expected, line)
        elif name == "coincident":
            require(not ticks, line)
        elif name == "narrow":
            with localcontext() as ctx:
                ctx.prec = 60
                left, right = Decimal(10) ** Decimal(a), Decimal(10) ** Decimal(b)
                # Every interval starts halfway between two integral log10 values.
                # The width in linear units is between 7 and 8 multiples of the step.
                step = Decimal(1).scaleb(math.floor(low) - 9)
                require(7 < (right - left) / step < 8, line)
                target = list(range(int(left / step) + 1, int(right / step) + 1))
                require([Decimal(i.split(",")[0]) / step for i in items] == target, line)
        else:
            require(name == "adjacent", line)
            if math.nextafter(low, high) < high:
                require(ticks, line)
        for shown, value, fraction in ticks:
            require(low <= value < high and 0 <= fraction < 1, line)
            require(fraction == (value - low) / (high - low), line)
            if name == "narrow":
                require(abs(math.log10(shown) - value) <= math.ulp(value), line)
            else:
                require(shown == value, line)
    needed = dict(linear=2205, log=637, negative=320)
    if repaired:
        needed.update(positive=320, narrow=49, adjacent=288, coincident=1)
    require(counts == needed, counts)
    require(missed == (0 if repaired else 315), missed)
    return dict(counts=counts, translatedMismatches=missed, digest=sha256(raw).hexdigest())


def compare(folder):
    reference = {}
    for build in ["pin", "current26", "master", "union79", "pinfix", "scale-001", "union80"]:
        repaired = build in {"pinfix", "scale-001", "union80"}
        for flag in ["ea", "da"]:
            raw = (folder / f"{build}-{flag}.panel").read_bytes()
            require(reference.setdefault(repaired, raw) == raw, (build, flag))
    first, second = [x.splitlines()[:2842] for x in (reference[False], reference[True])]
    require(first == second, "ordinary scale changed")
    return dict(before=check(reference[False], False), after=check(reference[True], True))


if __name__ == "__main__":
    print(json.dumps(compare(Path(sys.argv[1])), indent=2, sort_keys=True))
