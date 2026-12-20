from common import (
    Path,
    java,
    up,
    jar,
    source,
    git,
    sha,
    lock,
    require,
    read,
    dump,
    output,
    loads,
    root,
    hashlib,
)
import re


def groups(edges):
    # Tarjan, emitting prerequisites before their dependents.
    stack, active, seen, low = [], set(), {}, {}

    def visit(n):
        low[n] = seen[n] = len(seen)
        stack.append(n)
        active.add(n)
        for m in edges[n]:
            if m not in seen:
                yield from visit(m)
                low[n] = min(low[n], low[m])
            elif m in active:
                low[n] = min(low[n], seen[m])
        if low[n] == seen[n]:
            group = []
            while n in active:
                v = stack.pop()
                active.remove(v)
                group.append(v)
            yield sorted(group)

    for n in sorted(edges):
        if n not in seen:
            yield from visit(n)


def generate(check):
    from binary_inventory import reconcile
    from resource_inventory import audit
    from jsonschema import Draft202012Validator

    x = loads(
        output(*java("Inventory", up, jar, (source / "target/cp").read_text().strip()))
    )
    api, src = x["api"], x["sources"]
    for row in api.values():
        if re.match(r"^(?:/home/|/Users/|[a-zA-Z]:[\\/])", row.get("constant", "")):
            row["pathConstantSha256"] = hashlib.sha256(
                row.pop("constant").encode()
            ).hexdigest()
    names = {k: v["source"] for k, v in api.items() if "#" not in k}
    files = git("ls-files").splitlines()
    require(
        sorted(src) == sorted(f for f in files if f.endswith(".java")),
        "source exclusions",
    )
    x.update(
        pin=lock["sha"],
        failures=[],
        examples=[f for f in files if f.startswith("examples/")],
        tests=[
            f
            for f in files
            if "/test/" in f
            or re.search(r"(?:^test|Tests?\.java$|TestApp\.java$)", Path(f).name)
        ],
    )
    x["files"] = {f: sha(up / f) for f in files}
    res = x["resources"] = {
        f: dict(sha256=x["files"][f], consumers=[])
        for f in files
        if f.startswith("src/main/resources/")
    }
    edges = {}
    for f, r in src.items():
        text = (up / f).read_text()
        r["link"] = lock["url"][:-4] + "/blob/" + lock["sha"] + "/" + f
        r["notices"] = [
            s
            for s in [
                "Copyright",
                "All rights reserved",
                "Apache License",
                "GNU Lesser",
                "Eclipse Public",
                "BSD",
                "public domain",
            ]
            if s.lower() in text.lower()
        ]
        edges[f] = r["dependencies"] = sorted(
            {names[t] for t in r["references"] if t in names} - {f}
        )
        for file, resource in res.items():
            if Path(file).name in text:
                resource["consumers"].append(f)
    dynamic = audit(src, res)
    if not check and Path("inventory/generated.json").exists():
        previous = read("inventory/generated.json")
        require(
            previous["api"].keys() <= api.keys(),
            "vanished declaration, review pin change separately",
        )
    mapping = read("inventory/components.json")
    require(
        set(mapping) == {"pilot", "defaults", "validation"}
        and mapping["defaults"]["status"] == "inventoried",
        "unexpected mapping or exclusion",
    )
    pilotMap = mapping["pilot"]
    from metrics import mappings

    calls = mappings(api)
    covered = set().union(*calls.values())
    require(pilotMap["python"].keys() <= covered, "orphan pilot mapping")
    if check:
        require(read("inventory/test-api.json") == calls, "test mapping drift")
    else:
        from common import write

        write("inventory/test-api.json", calls)
    require(
        set(pilotMap) == set(mapping["defaults"])
        and pilotMap["status"] == "partial"
        and not mapping["defaults"]["python"]
        and not pilotMap["deviations"],
        "invalid pilot mapping",
    )
    require(
        len(set(pilotMap["python"].values())) == len(pilotMap["python"]),
        "name collision",
    )
    for field in ["expected", "independent", "benchmarks", "deviations"]:
        for path in pilotMap[field]:
            require(Path(path).is_file(), path)
    validation = mapping["validation"]
    require(
        set(validation) == set(mapping["defaults"])
        and validation["status"] == "partial",
        "validation mapping",
    )
    require(
        set(validation["tests"]) == {k.split(".")[0] for k in calls}, "suite mapping"
    )
    for field in ["expected", "independent", "benchmarks", "deviations"]:
        for path in validation[field]:
            require(Path(path).is_file(), path)
    require(validation["python"] == pilotMap["python"], "API names drift")
    public = {k for k, v in api.items() if "public" in v["modifiers"]}
    require(covered <= public, "orphan API mapping")
    g = x["components"] = {}
    for group in groups(edges):
        key = (
            group[0]
            .removeprefix("src/main/java/")
            .removesuffix(".java")
            .replace("/", ".")
        )
        for f in group:
            src[f]["component"] = key
        deps = sorted({src[d]["component"] for f in group for d in edges[f]} - {key})
        resources = {
            p: r["sha256"]
            for p, r in res.items()
            if set(group).intersection(r["consumers"])
        }
        g[key] = dict(
            sources=group,
            dependencies=deps,
            resources=resources,
            public=0,
            covered=0,
            mapping="defaults",
            order=len(g),
        )
    for k in public:
        component = g[src[api[k]["source"]]["component"]]
        component["public"] += 1
        if k in covered:
            component["covered"] += 1
            component["mapping"] = "validation"
    summary = x["summary"] = dict(
        sources=len(src),
        declarations=len(api),
        public=len(public),
        mapped=len(covered),
        components=len(g),
        partial=sum(bool(c["covered"]) for c in g.values()),
        complete=0,
        excluded=0,
        resources=len(res),
        unlinked=sum(not v["consumers"] for v in res.values()),
        dynamicSites=sum(len(r["dynamic"]) for r in src.values()),
        dynamicKinds=dynamic,
        indirectResources=sum("indirect" in r for r in res.values()),
        **reconcile(api, x["compiledOnly"]),
        compiledOnly=len(x["compiledOnly"]),
        unmatched=sum("unmatched" in a for a in api.values()),
    )
    print(summary)
    Draft202012Validator(read("inventory/schema.json")).validate(x)
    table = [
        "# Dependency queue",
        "",
        dump(summary),
        "",
        "Counts include public types and fields. Mapped means an explicit validation call site. See [workstream evidence](../docs/dashboard.md). No component is complete.",
        "",
        "| Component (first source) | Files | Prerequisites | Mapped / public | Gaps |",
        "|---|---:|---:|---:|---:|",
    ]
    for key, c in g.items():
        table.append(
            f"| [{key}]({src[c['sources'][0]]['link']}) | {len(c['sources'])} | {len(c['dependencies'])} | {c['covered']} / {c['public']} | {c['public']-c['covered']} |"
        )
    # One deterministic line per key in each large relation.
    data = (
        "{\n"
        + ",\n".join(
            dump(k)
            + ":"
            + (
                "{"
                + ",\n".join(dump(i) + ":" + dump(j) for i, j in sorted(v.items()))
                + "}"
                if isinstance(v, dict)
                else dump(v)
            )
            for k, v in sorted(x.items())
        )
        + "\n}\n"
    )
    require(str(root) not in data and "/home/" not in data, "local path")
    for file, text in [
        ("inventory/generated.json", data),
        ("inventory/coverage.md", "\n".join(table) + "\n"),
    ]:
        if check:
            require(Path(file).read_text() == text, "drift " + file)
        else:
            Path(file).write_text(text)
