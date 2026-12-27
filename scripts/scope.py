"""Make the gap between API evidence and reviewed behavior explicit."""

from collections import Counter, defaultdict
import re
import xml.etree.ElementTree as ET

from common import dump, jar, local, lock, require, sha, write

chem = "com.actelion.research.chem."
areas = {
    "models": "descriptor prediction properties mmp sar",
    "search": "hyperspace chemicalspaces shredder mcs",
    "docking": "docking interactions",
    "mechanics": "forcefield potentialenergy optimization",
    "coordinates": "conf coords alignment3d",
    "shape": "phesa phesaflex",
    "formats": "io name",
    "reactions": "reaction",
    "support": "contrib ugly",
    "interface": "dnd",
}
core = {
    "depiction": "Depictor DrawingObject",
    "identity": "Canonizer ESRGroup EZHalfParity IDCode MesoFragment StereoIsomer",
    "search": "SSSearcher StructureSearch SubstructureFilter ScaffoldHelper",
    "formats": "Smiles Molfile StructureTransfer",
    "coordinates": "Coordinates Molecule3D",
    "models": "AtomType DiversitySelector Clusterer",
    "support": "StringList",
}
families = {
    "interface": (
        "com.actelion.research.gui.",
        "com.actelion.research.jfx.",
        "info.clearthought.",
    ),
    "math": ("com.actelion.research.calc.", "smile.", "org.machinelearning."),
    "support": ("com.actelion.research.util.", "com.actelion.research.io."),
    "coordinates": ("org.openmolecules.chem.conf.",),
    "docking": ("org.openmolecules.chem.interaction.",),
}


def domain(owner):
    for name, prefixes in families.items():
        if owner.startswith(prefixes):
            return name
    require(owner.startswith(chem), "unknown namespace " + owner)
    package, dot, _ = owner[len(chem) :].partition(".")
    if dot:
        for name, groups in areas.items():
            if package in groups.split():
                return name
        raise ValueError("unknown chemistry area " + owner)
    simple = package.partition("$")[0]
    for name, words in core.items():
        if any(word in simple for word in words.split()):
            return name
    return "graph"


def type_access(api):
    """Classify declaring names, not whether arbitrary Java calls type check."""
    types = {name: row for name, row in api.items() if "#" not in name}
    visible = set()
    inherited = defaultdict(list)
    for name, row in sorted(types.items()):
        require(row["kind"] in {"CLASS", "INTERFACE", "ENUM"}, "invalid type " + name)
        parent, nested, _ = name.rpartition("$")
        # Verified against InnerClasses on this pin. A dollar in a future
        # top-level name needs explicit review rather than a guessed parent.
        require(not nested or parent in types, "missing enclosing type " + name)
        if "public" in row["modifiers"] and (not nested or parent in visible):
            visible.add(name)
            for method in row["inherited"]:
                inherited[method].append(name)

    return types, visible, inherited


def owner_routes(api, access=None):
    types, visible, inherited = access or type_access(api)
    result = {}
    for key, row in api.items():
        if row["kind"] not in ("METHOD", "CONSTRUCTOR") or "public" not in row["modifiers"]:
            continue
        owner = key.split("#")[0]
        require(owner in types, "missing declaring type " + owner)
        if owner in visible:
            result[key] = "publicChain"
        elif key in inherited:
            require(row["kind"] == "METHOD", "inherited constructor " + key)
            result[key] = "inheritedByPublic"
        else:
            result[key] = "restrictedChain"
    return result


def signature_types(key, types, visible):
    """Track erased object types independently of the declaring class."""
    descriptor = key.split("#", 1)[1].split("(", 1)[1]
    arguments, result = descriptor.split(")")
    fields = {}
    for side, text in (("Parameters", arguments), ("Return", result)):
        names = {name.replace("/", ".") for name in re.findall(r"L([^;]+);", text)}
        for name in names:
            require(name in types or name.startswith(("java.", "javax.", "javafx.",
                                                     "org.w3c.", "org.xml.")),
                    "unclassified descriptor type " + name)
        restricted = sorted(name for name in names if name in types and name not in visible)
        external = sorted(name for name in names if name not in types)
        if restricted:
            fields["restricted" + side] = restricted
        if external:
            fields["external" + side] = external
    return fields


def signature_summary(rows):
    counts = defaultdict(Counter)
    for row in rows.values():
        if "calls" not in row:
            continue
        bucket = counts[row["declaringType"]]
        for prefix in ("restricted", "external"):
            args = prefix + "Parameters" in row
            ret = prefix + "Return" in row
            bucket[prefix + "Parameters"] += args
            bucket[prefix + "Return"] += ret
            bucket[prefix + "Either"] += args or ret
    return dict(counts)


def owner_summary(rows):
    counts = defaultdict(Counter)
    owners = defaultdict(set)
    for key, row in rows.items():
        if "calls" in row:
            route = row["declaringType"]
            owners[route].add(key.split("#")[0])
            bucket = counts[route]
            bucket["callable"] += 1
            bucket["explicit"] += bool(row["calls"])
            bucket["entered"] += row["entered"]
            bucket["both"] += bool(row["calls"]) and row["entered"]
    return {k: dict(v, owners=len(owners[k])) for k, v in sorted(counts.items())}


def targets(inventory, calls, hits):
    api = inventory["api"]
    require(inventory["pin"] == lock["sha"], "scope pin")
    access = type_access(api)
    routes = owner_routes(api, access)
    types, visible, _ = access
    witnesses = defaultdict(list)
    for test, names in sorted(calls.items()):
        require(
            isinstance(names, list) and len(set(names)) == len(names),
            "call list " + test,
        )
        for name in names:
            witnesses[name].append(test)
    components = inventory["components"]
    owners = Counter()
    result = {}
    for key, row in sorted(api.items()):
        if "public" not in row["modifiers"]:
            continue
        component = inventory["sources"][row["source"]]["component"]
        owners[component] += 1
        owner = key.split("#")[0]
        entry = dict(component=component, domain=domain(owner), kind=row["kind"])
        require(
            component in components
            and row["source"] in components[component]["sources"],
            "mismatched source " + key,
        )
        if row["kind"] in ("METHOD", "CONSTRUCTOR"):
            entry.update(signature_types(key, types, visible))
            entry.update(declaringType=routes[key], entered=key in hits, calls=witnesses.pop(key, []))
        result[key] = entry
    require(not witnesses, "unknown public callable")
    require(set(owners) <= components.keys(), "unknown component")
    require(
        all(owners[c] == v["public"] for c, v in components.items()), "scope counts"
    )
    require(len(result) == inventory["summary"]["public"], "public row count")
    return result


def summary(rows, xml, totals):
    stats = defaultdict(Counter)
    for record in rows.values():
        counts = stats[record["domain"]]
        counts["declarations"] += 1
        if "calls" in record:
            counts["public"] += 1
            counts["explicit"] += bool(record["calls"])
            counts["entered"] += record["entered"]
            counts["both"] += record["entered"] and bool(record["calls"])
    tree = ET.parse(xml)
    for cls in tree.iter("class"):
        owner = cls.get("name").replace("/", ".")
        counters = stats[domain(owner)]
        for item in cls.findall("counter"):
            if item.get("type") in {"LINE", "BRANCH"}:
                name = item.get("type").lower()
                counters[name] += int(item.get("covered"))
                counters[name + "Total"] += int(item.get("missed")) + int(
                    item.get("covered")
                )
    for key, number in totals.items():
        require(sum(v[key] for v in stats.values()) == number, "scope totals " + key)
    # JaCoCo merges lines shared by classes at file level. Branches are additive.
    branch = tree.find("counter[@type='BRANCH']")
    require(
        sum(v["branch"] for v in stats.values()) == int(branch.get("covered")),
        "branches",
    )
    require(
        sum(v["branchTotal"] for v in stats.values())
        == int(branch.get("covered")) + int(branch.get("missed")),
        "branch denominator",
    )
    return dict(sorted(stats.items()))


def component_reach(components, rows):
    """Count exact callable overlaps without assigning scientific completion."""
    counts = {name: Counter() for name in components}
    for record in rows.values():
        if "calls" in record:
            bucket = counts[record["component"]]
            bucket["callable"] += 1
            bucket["explicit"] += bool(record["calls"])
            bucket["entered"] += record["entered"]
            bucket["both"] += bool(record["calls"]) and record["entered"]
    order = sorted(components, key=lambda name: components[name]["order"])
    full = []
    no_calls = []
    dependencies = {}
    for number, name in enumerate(order):
        group = components[name]
        require(group["order"] == number, "component order " + name)
        direct = group["dependencies"]
        require(
            len(direct) == len(set(direct)) and all(d in dependencies for d in direct),
            "component dependencies " + name,
        )
        dependencies[name] = set(direct).union(*(dependencies[d] for d in direct))
        count = counts[name]
        require(count["explicit"] == group["covered"], "component calls " + name)
        if not count["callable"]:
            no_calls.append(name)
        elif count["both"] == count["callable"]:
            full.append(name)
    return dict(
        total=len(order),
        withCalls=sum(c["explicit"] > 0 for c in counts.values()),
        withEntries=sum(c["entered"] > 0 for c in counts.values()),
        withoutCallables=no_calls,
        allCalledAndEntered=[
            dict(
                component=name,
                signatures=counts[name]["callable"],
                dependencies=len(dependencies[name]),
                dependenciesMissingOverlap=len(dependencies[name].difference(full)),
            )
            for name in full
        ],
    )


def capture(inventory, calls, hits, xml, totals, folder=local):
    rows = targets(inventory, calls, hits)
    groups = summary(rows, xml, totals)
    table = folder / "api-scope.jsonl"
    with table.open("w") as f:
        for name, record in rows.items():
            f.write(dump(dict(id=name, **record)) + "\n")
    write(
        folder / "scope.json",
        dict(
            status="pending-independent-review",
            pin=lock["sha"],
            jar=sha(jar),
            inventory=sha("inventory/generated.json"),
            tests=sha("inventory/test-api.json"),
            classification=sha(__file__),
            records=sha(table),
            groups=groups,
            declaringTypes=owner_summary(rows),
            signatures=signature_summary(rows),
            components=component_reach(inventory["components"], rows),
        ),
    )
