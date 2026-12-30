"""Check canonical decoding against the explicit graph in the frozen NCI subset."""

from collections import Counter, defaultdict
import os
import re
from tempfile import TemporaryDirectory

from common import Path, jar, local, lock, output, read, require, run, sha, write

PROBE = Path("validation/differential/NciRoundTrip.java")
INPUT = "91e71c015f14939837f2943dcc904f7c87e5a3a0124d82b05c28ad2f23004def"

elements = ("_ H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
            "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs "
            "Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb "
            "Bi Po At Rn Fr Ra Ac Th").split()

def trace(text):
    """Follow the explicit syntax in first_5K.smi only, without valence inference."""
    tokens = re.findall(r"\[[^\]]+\]|Cl|Br|[BCNOPSFI]|%\d\d|[0-9().=#-]", text)
    require(tokens and "".join(tokens) == text, "unsupported syntax")
    atoms, edges, branches, rings = [], [], [], {}
    current = order = None
    for t in tokens:
        if t == "(":
            require(current is not None, "branch before atom")
            branches.append(current)
        elif t == ")":
            require(branches, "extra closing parenthesis")
            current = branches.pop()
        elif t == ".":
            current = None
        elif t in ("-", "=", "#"):
            require(order is None, "duplicate order")
            order = "-=#".index(t) + 1
        elif t[0].isdigit() or t.startswith("%"):
            require(current is not None, "closure before atom")
            if t in rings:
                start, prior = rings.pop(t)
                require(not prior or not order or prior == order, "conflicting closure")
                edges.append((start, current, prior or order or 1))
            else:
                rings[t] = (current, order)
            order = None
        else:
            atom = re.fullmatch(r"([A-Z][a-z]?)(?:H\d*)?([+-]+)?(\d*)", t.strip("[]"))
            require(atom is not None, "unsupported atom")
            symbol, sign, count = atom.groups()
            charge = (int(count) if count else len(sign or "")) * (-1 if sign and sign.startswith("-") else 1)
            if current is not None:
                edges.append((current, len(atoms), order or 1))
            current, order = len(atoms), None
            atoms.append((elements.index(symbol), charge))
    require(not rings and not branches and order is None, "unfinished input")
    return atoms, sorted(edges)


def rings(n, edges):
    """Count components of the changed edges. These need not be perceived rings."""
    neighbors = defaultdict(dict)
    seen = set()
    for i, j, a, b, aromatic in edges:
        if not (0 <= i < j < n and (i, j) not in seen):
            raise ValueError("invalid endpoint")
        seen.add((i, j))
        require(aromatic in (0, 1), "invalid aromatic flag")
        if a == b:
            continue
        if aromatic != 1 or {a, b} != {1, 2}:
            raise ValueError("unexpected order change")
        neighbors[i][j] = neighbors[j][i] = b - a
    for values in neighbors.values():
        if sorted(values.values()) != [-1, 1]:
            raise ValueError("unbalanced exchange")
    sizes = Counter()
    remaining = set(neighbors)
    while remaining:
        stack = [next(iter(remaining))]
        size = 0
        while stack:
            i = stack.pop()
            if i in remaining:
                size += 1
                remaining.remove(i)
                stack.extend(neighbors[i])
        if size % 2 or size < 4:
            raise ValueError("cycle size")
        sizes[size] += 1
    return sizes


def inspect(text, key, code, row):
    header, edge_list = row.split(" | ")
    name, observed, *fields = header.split()
    require((name, observed) == (key, code), "identity")
    atoms, expected = trace(text)
    require([tuple(map(int, f.split(":"))) for f in fields] == atoms, "labels")
    edges = [tuple(map(int, e.split(":"))) for e in edge_list.split()]
    require(sorted(e[:3] for e in edges) == expected, "written bonds")
    return len(atoms), len(edges), rings(len(atoms), edges)


def analyze(records, answers, rows):
    totals = Counter()
    sizes = Counter()
    per_record = Counter()
    seen = set()
    for line, answer, row in zip(records, answers, rows, strict=True):
        text, key = line.split()
        require(key not in seen and answer["id"] == key and answer["status"] == "ok"
                and answer["reference"]["sha"] == lock["sha"], "NCI reference")
        seen.add(key)
        n, m, counts = inspect(text, key, answer["result"]["idcode"], row)
        totals.update(atoms=n, bonds=m, changed=sum(k*v for k, v in counts.items()))
        sizes.update(counts)
        per_record[sum(counts.values())] += 1
    require(len(seen) == 4999, "incomplete NCI panel")
    return dict(totals=totals, sizes=sizes, perRecord=per_record)


def main():
    folder = local / "nci"
    result = folder / "round-trip.json"
    result.unlink(missing_ok=True)
    source = folder / "first_5K.smi"
    build = read(local / "build.json")
    require(sha(source) == INPUT and build["inputs"]["pin"] == lock
            and sha(jar) == build["jar"], "input or pin")
    records = source.read_text().splitlines()
    answers = read(folder / "java.json")
    reference = None
    binding = (sha(__file__), sha(PROBE))
    with TemporaryDirectory() as work:
        run("javac", "-proc:none", "-cp", jar, "-d", work, PROBE, timeout=60)
        for cpus in (1, 2):
            reverse = cpus == 2
            data = "\n".join(records[::-1] if reverse else records) + "\n"
            for args in ([], ["noCoordinates"]):
                rows = output("java", "-Xmx384m", f"-XX:ActiveProcessorCount={cpus}",
                              "-cp", work + os.pathsep + str(jar), "NciRoundTrip", *args,
                              input=data, timeout=120).splitlines()
                if reverse:
                    rows.reverse()
                if reference is None:
                    reference = rows
                require(rows == reference, "coordinate or order dependence")
    report = analyze(records, answers, reference)
    require(sha(jar) == build["jar"] and sha(source) == INPUT, "changed inputs")
    require((sha(__file__), sha(PROBE)) == binding, "changed probes")
    write(result, dict(pin=lock["sha"], jar=build["jar"], input=INPUT,
                       probe=sha(PROBE), comparator=sha(__file__), **report))
    print(report)


if __name__ == "__main__":
    main()
