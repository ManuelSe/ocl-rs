"""Portable mapped alkene fixtures. No Java observations are accepted as facts."""

from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re

from jsonschema import Draft202012Validator
from common import jar, lock, local, run, output, read, dump, sha, write, require

ROOT = Path(__file__).resolve().parents[1]
SPEC = ROOT / "validation/specs/alkenes.json"
FACTS = ROOT / "validation/scientific/alkene-facts.json"
PROBE = ROOT / "validation/differential/BranchedTransit.java"
STEPS = list(
    product(
        ("original", "flipped"),
        ("parse", "smiles", "all", "maps", "invent"),
        ("reactant", "product"),
    )
)
SIZES = {"linear": 4, "three": 5, "four": 6, "coupled": 6}


@lru_cache
def contract(name):
    document = read(ROOT / "contracts" / (name + ".schema.json"))
    Draft202012Validator.check_schema(document)
    return Draft202012Validator(document)


def exact_types(x):
    if isinstance(x, dict):
        for value in x.values():
            exact_types(value)
    elif isinstance(x, list):
        for value in x:
            exact_types(value)
    else:
        require(type(x) in {int, str}, "non-discrete value")


def validate(spec, facts):
    for data, name in [(spec, "alkenes"), (facts, "alkene-facts")]:
        contract(name).validate(data)
        exact_types(data)
        require(data["pin"] == lock["sha"], "stale pin")
    cases = spec["cases"]
    require(len(cases) == 12 and sum(len(e["sites"]) for e in facts["facts"]) == 14, "v1 inventory")
    ids = [c["id"] for c in cases]
    require(all(re.fullmatch("[a-z][a-z0-9-]+", i) for i in ids), "id")
    require(ids == [f["id"] for f in facts["facts"]] and len(ids) == len(set(ids)), "case identity")
    require({c["category"] for c in cases} == set(SIZES), "categories")
    for case, entry in zip(cases, facts["facts"], strict=True):
        sources = case["smiles"].split(">>")
        require(len(sources) == 2 and "\n" not in case["smiles"], "roles")
        refs = []
        for source in sources:
            pairs = re.findall(r"\[(F|Cl|Br|I|CH|C):([1-9][0-9]{0,2})\]", source)
            residual = re.sub(r"\[(F|Cl|Br|I|CH|C):([1-9][0-9]{0,2})\]", "", source)
            require(set(residual) <= set("()/\\="), "unexpected token")
            labels = {int(k): a for a, k in pairs}
            require(len(labels) == len(pairs) == SIZES[case["category"]], "maps")
            refs.append(labels)
        require(refs[0] == refs[1], "map identity")
        endpoints = []
        for site in entry["sites"]:
            a, b = site["endpoints"]
            require(a < b and a not in endpoints and b not in endpoints, "bond endpoints")
            endpoints.extend([a, b])
            used = [a, b]
            for key, x in (("left", a), ("right", b)):
                u, v = site[key]
                require(u < v and labels.get(x) == ("CH" if u == 0 else "C"), "outer order")
                used.extend(k for k in (u, v) if k)
            require(len(used) == len(set(used)) and set(used) <= labels.keys(), "site maps")
        require(len(endpoints) == (4 if case["category"] == "coupled" else 2), "site count")


def digest(case):
    return sha256(case["smiles"].encode("ascii")).hexdigest()


def parse(row, case):
    key, *fields = row.split("\t")
    require(key == case["id"] and len(fields) == len(STEPS), "frame count or order")
    observations = []
    for field, (order, stage, role) in zip(fields, STEPS, strict=True):
        bonds = []
        for item in field.split(";"):
            a, b, l, r, s, t, p = map(int, item.split(":"))
            bonds.append(dict(endpoints=[a, b], left=[l, r], right=[s, t], parity=p))
        observations.append(
            dict(
                order=order,
                stage=stage,
                role=role,
                bonds=sorted(bonds, key=lambda x: x["endpoints"]),
            )
        )
    return dict(
        schema=1, id=key, pin=lock["sha"], inputDigest=digest(case), observations=observations
    )


def compare(spec, facts, rows):
    validate(spec, facts)
    require(len(rows) == len(spec["cases"]), "missing result")
    count = 0
    for case, entry, row in zip(spec["cases"], facts["facts"], rows, strict=True):
        contract("alkene-trace").validate(row)
        exact_types(row)
        require(
            row["pin"] == lock["sha"]
            and row["id"] == case["id"]
            and row["inputDigest"] == digest(case),
            "binding",
        )
        for obs, step in zip(row["observations"], STEPS, strict=True):
            require((obs["order"], obs["stage"], obs["role"]) == step, "step")
            require(len(obs["bonds"]) == len(entry["sites"]), "bond count")
            for bond, site in zip(obs["bonds"], entry["sites"], strict=True):
                require(bond["endpoints"] == site["endpoints"], "endpoints")
                opposite = site[obs["role"]] == "opposite"
                for side in ("left", "right"):
                    a, b = bond[side]
                    require(sorted([a, b]) == site[side] and a != 0, "neighbors")
                    opposite ^= a < b
                require(
                    bond["parity"] == (1 if opposite else 2), case["id"] + " parity " + str(step)
                )
                count += 1
    return count


def binding():
    manifest = ROOT / "validation/datasets/SHA256SUMS"
    rows = [line.split() for line in manifest.read_text().splitlines()]
    for path in [SPEC, FACTS]:
        matches = [
            row[0] for row in rows if len(row) == 2 and row[1] == path.relative_to(ROOT).as_posix()
        ]
        require(matches == [sha(path)], "fixture checksum")
    sources = [
        SPEC,
        FACTS,
        PROBE,
        Path(__file__),
        *(
            ROOT / "contracts" / (name + ".schema.json")
            for name in ("alkenes", "alkene-facts", "alkene-trace")
        ),
    ]

    return dict(jar=sha(jar), sources={p.relative_to(ROOT).as_posix(): sha(p) for p in sources})


def replay(folder):
    from common import loads

    target = folder / "alkenes.jsonl"
    meta = read(folder / "alkene-inputs.json")
    start = binding()
    require(meta.get("observations") == sha(target), "altered trace")
    rows = [loads(line) for line in target.read_text().splitlines()]
    count = compare(read(SPEC), read(FACTS), rows)
    require(
        dump(meta) == dump(dict(**start, observations=sha(target), checks=count)), "input binding"
    )
    require(start == binding(), "changed inputs")
    return rows


def capture(folder):
    start = binding()
    spec = read(SPEC)
    facts = read(FACTS)
    validate(spec, facts)
    require(start["jar"] == read(local / "build.json")["jar"], "changed jar")
    request = "".join(c["id"] + "\t" + c["smiles"] + "\n" for c in spec["cases"])
    with TemporaryDirectory() as tmp:
        run("javac", "-proc:none", "-encoding", "UTF-8", "-cp", jar, "-d", tmp, PROBE, timeout=30)
        rows = None
        for flag in ["-ea", "-da"]:
            raw = output(
                "java",
                flag,
                "-XX:ActiveProcessorCount=2",
                "-Xmx256m",
                "-cp",
                tmp + os.pathsep + str(jar),
                "BranchedTransit",
                input=request,
                timeout=60,
            )
            batch = [
                parse(line, case)
                for line, case in zip(raw.splitlines(), spec["cases"], strict=True)
            ]
            require(rows is None or dump(batch) == dump(rows), "assertion mode")
            rows = batch
    require(start == binding(), "changed inputs")
    count = compare(spec, facts, rows)
    controls(spec, facts, rows)
    target = folder / "alkenes.jsonl"
    with target.open("x") as fp:
        for row in rows:
            print(dump(row), file=fp)
    write(folder / "alkene-inputs.json", dict(**start, observations=sha(target), checks=count))
    print(len(rows), "alkene cases", count, "mapped bond checks")
    require(dump(replay(folder)) == dump(rows), "trace serialization")
    return rows


def controls(spec, facts, rows):
    from copy import deepcopy
    from jsonschema import ValidationError

    inputs = [spec, facts, rows]
    first = (2, 0, "observations", 0)
    bond = (*first, "bonds", 0)
    cases = [
        ((0, "pin"), "0" * 40),
        ((0, "cases", 0, "id"), spec["cases"][1]["id"]),
        ((0, "cases", 0, "smiles"), spec["cases"][0]["smiles"].replace(":2", ":1")),
        ((1, "facts", 0, "sites", 0, "left"), [1, 0]),
        ((1, "facts", 0, "sites", 0, "reactant"), "same"),
        ((1, "facts"), facts["facts"][:-1]),
        ((2,), rows[:-1]),
        ((2, 1), rows[0]),
        ((2, 0, "inputDigest"), "0" * 64),
        ((*first, "stage"), "invent"),
        ((*first, "bonds"), []),
        ((*bond, "parity"), 1.0),
        ((*bond, "parity"), True),
        ((*bond, "parity"), 3),
        ((*bond, "parity"), 2),
        ((*bond, "left"), [0, 1]),
        ((*bond, "right"), [9, 0]),
        ((*bond, "endpoints"), [3, 2]),
    ]
    for path, value in cases:
        damaged = deepcopy(inputs)
        node = damaged
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
        try:
            compare(*damaged)
        except (ValueError, ValidationError):
            continue
        raise AssertionError("undetected alkene change " + str(path))
    # Swapping an index reference and its parity together must be accepted.
    permuted = deepcopy(rows)
    target = permuted[4]["observations"][0]["bonds"][0]
    target["left"].reverse()
    target["parity"] = 3 - target["parity"]
    compare(spec, facts, permuted)
    print(len(cases), "alkene corruptions rejected and one index permutation accepted")


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("candidate", type=Path)
    print("Replayed", len(replay(cli.parse_args().candidate)), "alkene traces")
