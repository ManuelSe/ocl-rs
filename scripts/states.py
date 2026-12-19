"""Language-neutral graph traces. Independent predicates run before observation diffs."""

from copy import deepcopy
from common import (
    Path,
    read,
    loads,
    schema,
    require,
    sha,
    java,
    output,
    dump,
    lock,
    write,
)

spec = Path("validation/specs/states.json")
facts = Path("validation/scientific/state-facts.json")
baseline = Path("validation/reference/states.provisional.jsonl")


def cycles(f, name):
    """Shortest cycle through an edge = shortest detour after cutting it, plus one."""
    edges = f["ready"]["bonds"]
    sizes = [0] * f["atoms"]
    for cut, info in enumerate(f["bondInfo"]):
        e = edges[cut]
        seen = {e["a"]}
        frontier = seen.copy()
        distance = 0
        while frontier and e["b"] not in seen:
            frontier = {
                v
                for i, t in enumerate(edges)
                if i != cut
                for u, v in [(t["a"], t["b"]), (t["b"], t["a"])]
                if u in frontier
            } - seen
            seen.update(frontier)
            distance += 1
        size = distance + 1 if e["b"] in seen else 0
        require(
            info["ringSize"] == size and (size or not info["aromatic"]),
            name + " ring edge " + str(cut),
        )
        if size:
            for atom in [e["a"], e["b"]]:
                sizes[atom] = min(sizes[atom] or size, size)
    require([a["ringSize"] for a in f["atomInfo"]] == sizes, name + " shortest cycles")
    require(
        all(size or not a["aromatic"] for a, size in zip(f["atomInfo"], sizes)),
        name + " aromatic atom",
    )


def check_frame(f, name):
    raw, ready = f["raw"], f["ready"]
    a, b = f["atomMap"], f["bondMap"]
    for k, m in [("atoms", a), ("bonds", b)]:
        require(
            len(raw[k]) == len(ready[k]) == len(m) and sorted(m) == list(range(len(m))),
            name + " permutation",
        )
    for i, j in enumerate(a):
        require(raw["atoms"][i] == ready["atoms"][j], name + " atom mapping")
    for i, j in enumerate(b):
        e = raw["bonds"][i]
        expected = dict(e, a=a[e["a"]], b=a[e["b"]])
        require(expected == ready["bonds"][j], name + " edge mapping")
    require(
        f["atoms"] == len(f["atomInfo"]) <= len(a)
        and f["bonds"] == len(f["bondInfo"]) <= len(b),
        name + " count",
    )

    cycles(f, name)


def fields(f):
    atoms = f["ready"]["atoms"]
    bonds = f["ready"]["bonds"]
    return dict(
        net=sum(a["charge"] for a in atoms),
        charges=sorted(a["charge"] for a in atoms),
        elements=[a["z"] for a in atoms],
        maps=[a["map"] for a in atoms],
        mass=sorted(a["isotope"] for a in atoms if a["isotope"]),
        orders=sorted(b["order"] for b in bonds),
        allAtoms=len(atoms),
        allBonds=len(bonds),
        atomMap=f["atomMap"],
        bondMap=f["bondMap"],
        atomCip=[a["cip"] for a in f["atomInfo"]],
        bondCip=[b["cip"] for b in f["bondInfo"]],
        cip=sorted(a["cip"] for a in f["atomInfo"] if a["cip"]),
        sizes=sorted(a["ringSize"] for a in f["atomInfo"] if a["ringSize"]),
        ringAtoms=sum(a["ringSize"] > 0 for a in f["atomInfo"]),
        ringBonds=sum(b["ringSize"] > 0 for b in f["bondInfo"]),
        aromaticAtoms=sum(a["aromatic"] for a in f["atomInfo"]),
        aromaticBonds=sum(b["aromatic"] for b in f["bondInfo"]),
    )


def science(cases, rows, checks):
    by_id = {r["id"]: r["frames"] for r in rows}
    require(
        len(rows) == len(by_id) and list(by_id) == [c["id"] for c in cases],
        "trace keys/order",
    )
    for c in cases:
        frames = by_id[c["id"]]
        require(len(frames) == len(c["edits"]) + 1, c["id"] + " step count")
        for n, f in enumerate(frames):
            check_frame(f, c["id"] + str(n))
    seen = set()
    for x in checks["facts"]:
        k = (x["at"], x["step"], x["field"])
        require(k not in seen, "duplicate fact")
        seen.add(k)
        value = fields(by_id[k[0]][k[1]])[k[2]]
        require(dump(value) == dump(x["expected"]), f'{k} {value} fails {x["why"]}')
    for x in checks["identities"]:
        a = by_id[x["a"]][x["step"]]["idcode"]
        b = by_id[x["b"]][x["other"]]["idcode"]
        require((a == b) == x["same"], x["a"] + " vs " + x["b"] + " " + x["why"])


def capture(path, command=None):
    inputs = read(spec)
    schema("states").validate(inputs)
    require(inputs["pin"] == lock["sha"], "state pin")
    cases = inputs["cases"]
    checks = read(facts)
    schema("state-facts").validate(checks)
    payload = "".join(dump(c) + "\n" for c in cases)
    result = output(*(command or java("StateTrace")), input=payload, timeout=60)
    rows = [loads(line) for line in result.splitlines()]
    schema("traces").validate(rows)
    science(cases, rows, checks)
    path.mkdir(parents=True, exist_ok=True)
    (path / "states.jsonl").write_text("".join(dump(r) + "\n" for r in rows))
    write(
        path / "state-inputs.json",
        dict(
            spec=sha(spec),
            facts=sha(facts),
            comparator=sha(__file__),
            source=sha("validation/java/src/main/java/StateTrace.java"),
            pin=lock["sha"],
        ),
    )
    print(
        len(rows),
        "traces",
        sum(len(r["frames"]) for r in rows),
        "frames",
        len(checks["facts"]),
        "facts",
        len(checks["identities"]),
        "identity relations",
    )
    return rows


def controls(rows):
    cases, checks = read(spec)["cases"], read(facts)
    for name, step, key, value in [
        ("ionize", 1, "charge", -1),
        ("fused", 0, "aromatic", False),
        ("bond-map", 5, "bondMap", [0, 1]),
        ("hydrogen-map", 5, "atomMap", [0, 1, 2]),
        ("right", 0, "mirror", None),
        ("orders", 1, "drop", None),
        ("rr", 0, "cip", 2),
        ("meso", 0, "shift", None),
        ("cis", 0, "bondCip", 1),
        ("hydrogen-map", 7, "mass", 0),
        ("biphenyl", 0, "swap", None),
        ("pendant", 0, "swap", None),
    ]:
        mutant = {r["id"]: r for r in deepcopy(rows)}
        frames = mutant[name]["frames"]
        f = frames[step]
        if key == "charge":
            for table in ["raw", "ready"]:
                f[table]["atoms"][0][key] = value
        elif key in ("aromatic", "cip"):
            f["atomInfo"][1][key] = value
        elif key == "shift":
            info = f["atomInfo"]
            info[0], info[1] = info[1], info[0]
        elif key == "bondCip":
            f["bondInfo"][1]["cip"] = value
        elif key == "mass":
            for table in ["raw", "ready"]:
                f[table]["atoms"][2]["isotope"] = value
        elif key == "swap":
            info = f["bondInfo"]
            i = next(i for i, b in enumerate(info) if b["ringSize"])
            j = next(i for i, b in enumerate(info) if not b["ringSize"])
            info[i], info[j] = info[j], info[i]
        elif key == "mirror":
            f["idcode"] = mutant["left"]["frames"][0]["idcode"]
        elif key == "drop":
            frames.pop(step)
        else:
            f[key] = value
        try:
            science(cases, list(mutant.values()), checks)
        except ValueError:
            print("detected state control", key)
        else:
            raise ValueError("surviving state control " + key)


def compare(expected, actual):
    require(len(expected) == len(actual), "trace count")
    for x, y in zip(expected, actual, strict=True):
        require(dump(x) == dump(y), "trace drift " + x["id"])
