"""Reject damaged field traces even when both energies change by the same amount."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys

import plus_fields
import plus_scale


def rejected(path):
    try:
        plus_fields.compare(path)
    except ValueError:
        return
    raise AssertionError("damaged trace accepted")


def check(path):
    lines = path.read_text().splitlines()
    with TemporaryDirectory() as d:
        target = Path(d) / "trial.tsv"
        for bad in (
            lines[1:],
            lines[:-1],
            lines + [lines[0]],
            [lines[0].replace("false", "true"), *lines[1:]],
        ):
            target.write_text("\n".join(bad) + "\n")
            rejected(target)
        for index, value in ((5, "0"), (6, "nan"), (4, "inf")):
            first = lines[0].split()
            first[index] = value
            target.write_text(" ".join(first) + "\n")
            rejected(target)
        for index, kind in ((4, "energy"), (6, "gradient")):
            first = lines[0].split()
            first[index] = str(float(first[index]) + 1)
            target.write_text("\n".join([" ".join(first), *lines[1:]]) + "\n")
            assert kind in plus_fields.compare(target)["failures"]
        both = []
        for line in lines[:2]:
            fields = line.split()
            fields[4] = str(float(fields[4]) + 1)
            both.append(" ".join(fields))
        target.write_text("\n".join(both + lines[2:]) + "\n")
        assert "energy" not in plus_fields.compare(target)["failures"]
        observed = plus_scale.check({"trial": target})["java"]["trial"]["checks"]
        assert observed["energyOutside"] == 2
        print("10 controls passed including matching energy offsets")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
