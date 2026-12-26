"""Compare Java radius getters with data from two uninstalled wheels."""

import argparse
import ast
import sqlite3
import zipfile
from contextlib import closing
from decimal import Decimal

from common import Path, jar, local, lock, output, read, require, sha

ase = "ase-3.26.0-py3-none-any.whl"
mendeleev = "mendeleev-1.1.0-py3-none-any.whl"
hashes = {
    ase: "77fd0e609bd3868006d4bb3bb95cdc4081d9e292ac84f6c9fb564b5751d2689e",
    mendeleev: "be3f3468d444ba30d0db6eff3b0660a76637b6f34177a7c18860592fcb718a47",
}


def tables(folder):
    for name, digest in hashes.items():
        require(sha(folder / name) == digest, "wheel mismatch " + name)
    with zipfile.ZipFile(folder / ase) as wheel:
        source = wheel.read("ase/data/vdw_alvarez.py").decode()
    # Read the numeric literals without importing the wheel or NumPy.
    (values,) = [
        node for node in ast.walk(ast.parse(source)) if isinstance(node, ast.List)
    ]
    vdw = {}
    for z, node in enumerate(values.elts):
        value = ast.get_source_segment(source, node)
        if 1 <= z <= 99 and value != "np.nan":
            vdw[z] = Decimal(value)
    with (
        zipfile.ZipFile(folder / mendeleev) as wheel,
        closing(sqlite3.connect(":memory:")) as db,
    ):
        db.deserialize(wheel.read("mendeleev/elements.db"))
        rows = db.execute("""
            SELECT atomic_number, symbol, covalent_radius_pyykko,
                   covalent_radius_pyykko_double, covalent_radius_pyykko_triple
            FROM elements ORDER BY atomic_number
        """).fetchall()
    require([row[0] for row in rows] == list(range(1, 119)), "element order")
    missing = [s for z, s, *_ in rows if z <= 99 and z not in vdw]
    require(missing == "Pm Po At Rn Fr Ra".split(), "Alvarez gaps")
    return vdw, rows


def compare(observations, vdw, rows):
    different = []
    for line, row in zip(observations.splitlines(), rows, strict=True):
        z, symbol, single, double, triple = row
        number, radius, covalent = line.split()
        require(int(number) == z, "getter order")
        if z in vdw:
            require(Decimal(radius) == vdw[z], "van der Waals " + symbol)
        maximum = max(round(x) for x in (single, double, triple) if x is not None)
        require(Decimal(covalent) * 100 == maximum, "covalent " + symbol)
        if maximum != round(single):
            different.append(symbol)
    require(
        different == "Ne Na Ar Cu Zn Kr Ag Cd In Xe Hg Tl Rn Cn".split(),
        "single bond differences",
    )
    print(f"{len(vdw)} van der Waals, {len(rows)} covalent, "
          f"{len(different)} differ from single bond")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheels", type=Path)
    data = tables(parser.parse_args().wheels)
    build = read(local / "build.json")
    require(build["inputs"]["pin"] == lock and build["jar"] == sha(jar), "run build-java")
    command = ("java", "-cp", jar, "validation/regression/ElementRadii.java")
    first = output(*command)
    require(first == output(*command) and sha(jar) == build["jar"], "replay drift")
    compare(first, *data)
