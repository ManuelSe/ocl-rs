"""Read comparable, independently checked SomScoring captures. Exit 2 retains open differences."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import math
import re
import sys


def check(ok, message):
    if not ok:
        raise ValueError(message)


def winner():
    # At each of sixteen steps the single reference retains fraction (1-a)
    # of its earlier value and gets fraction a of the alternating input.
    # Expand into an exact weighted sum, independent of Java rounding.
    weights = [Fraction(16 - i, 32) for i in range(16)]
    return 11 * math.prod(1 - w for w in weights) + sum(
        (1 if i % 2 else -1) * w * math.prod(1 - v for v in weights[i + 1 :])
        for i, w in enumerate(weights)
    )


def values(line, names):
    fields = line.split()
    check(len(fields) == len(names), "summary field count")
    row = {}
    for key, field in zip(names, fields, strict=True):
        label, number = field.split("=")
        check(label == key and number.isdecimal(), "invalid summary")
        row[key] = int(number)
    return row


def audit(data):
    lines = data.decode("ascii").splitlines()
    check(len(lines) == 14, "missing or extra rows")
    g = values(lines[0], ["total", "quick", "npe", "exact", "overrun"])
    t = values(lines[1], ["saved", "queries", "npe", "overrun", "nonfinite", "unchanged"])
    check(g["total"] == g["quick"] + g["npe"] == g["exact"] + g["overrun"] == 10800, "grid size")
    check(t["saved"] == 108 and t["queries"] == 216, "train and reload size")
    check(
        t["npe"] <= 216 and t["overrun"] <= 216 and t["nonfinite"] <= 108 and t["unchanged"] <= 12,
        "impossible count",
    )
    obs = {}
    failed = []
    target = float(winner())
    for row in lines[2:]:
        key, weight, ref = row.split()
        a, x = float(weight), float(ref)
        check(
            key not in obs and math.isfinite(x) and (weight == "NaN" or math.isfinite(a)),
            "invalid mode or value",
        )
        obs[key] = [weight, ref]
        if a != 1 / 32 or abs(x - target) > 1e-14:
            failed.append(int(key))
    check(
        set(obs) == {str(k | t | f) for k in range(3) for t in (0, 8) for f in (0, 32)},
        "wrong mode",
    )
    check(
        t["nonfinite"] == sum(w == "NaN" for w, _ in obs.values()), "inconsistent nonfinite weights"
    )
    return dict(raw=sha256(data).hexdigest(), grid=g, training=t, oneCell=obs, failedModes=failed)


def main(folder, keys):
    check(keys and len(set(keys)) == len(keys), "supply unique labels")
    records = {}
    for key in keys:
        check(re.fullmatch("[a-z0-9-]+", key), "invalid label")
        captures = [
            (folder / f"{key}-{cpu}-{flag}.tsv").read_bytes()
            for cpu in (1, 2)
            for flag in ("ea", "da")
        ]
        check(len(set(captures)) == 1, "unstable CPU or assertion modes")
        records[key] = audit(captures[0])
    print(
        json.dumps(
            dict(expectedReference=str(winner()), expectedWeight="1/32", builds=records),
            indent=2,
            sort_keys=True,
        )
    )
    return (
        2
        if any(
            r["failedModes"]
            or any(r[k][m] for k in ["grid", "training"] for m in ["overrun", "npe"])
            or r["training"]["unchanged"]
            for r in records.values()
        )
        else 0
    )


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), sys.argv[2:]))
