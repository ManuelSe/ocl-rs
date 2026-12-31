import base64, copy, tempfile, subprocess
from common import (
    Path,
    local,
    read,
    write,
    require,
    sha,
    schema,
    java,
    loads,
    output,
    dump,
)

baseline = Path("validation/reference/provisional.json")
spec = "validation/specs/pilot.json"
facts = "validation/scientific/facts.json"


def contracts():
    for n in ["depiction", "artifact", "batch", "request", "response"]:
        v = schema(n)
        v.validate(read("contracts/" + n + ".json"))
        require(not v.is_valid(read("contracts/" + n + ".invalid.json")), n)
    dep = read("contracts/depiction.json")
    require(
        loads(dep["content"][1]["text"]) == dep["structuredContent"], "text fallback"
    )
    require(
        base64.b64decode(dep["content"][0]["data"], validate=True).startswith(
            b"\x89PNG\r\n\x1a\n"
        ),
        "PNG",
    )


def query(id, op, data):
    return dict(schema=1, id=id, op=op, input=data, options={})


def execute(rows):
    v = schema("request")
    for r in rows:
        v.validate(r)
    raw = output(
        *java("Runner"), input="".join(dump(r) + "\n" for r in rows), timeout=60
    )
    results = [loads(line) for line in raw.splitlines()]
    validate(rows, results)
    return results


def validate(rows, results):
    v = schema("response")
    require(len(results) == len(rows) > 0, "result count")
    require(len({r["id"] for r in rows}) == len(rows), "duplicate request")
    for q, r in zip(rows, results, strict=True):
        v.validate(r)
        require((q["id"], q["op"]) == (r["id"], r["op"]), "identity or order")
        if r["status"] == "ok" and r["op"] in ("inspect", "decode"):
            m = r["result"]
            require(m["atoms"] <= m["allAtoms"] == len(m["table"]), "atom count")
        if r["op"] == "batch":
            validate(q["input"], r["result"])


def science(results, assertions):
    observations = {r["id"]: r for r in results}
    require(
        len({(i, k) for i, k, _, _ in assertions}) == len(assertions), "duplicate fact"
    )
    for i, k, value, why in assertions:
        r = observations[i]["result"]
        t = r["table"]
        fields = dict(
            r,
            carbons=sum(a["z"] == 6 for a in t),
            charged=sum(a["charge"] != 0 for a in t),
            masses=sorted(a["mass"] for a in t if a["mass"]),
            net=sum(a["charge"] for a in t),
        )
        require(dump(fields[k]) == dump(value), f"{i}.{k} {why}")


def capture(agent=None):
    cases = read(spec)
    schema("specs").validate(cases)
    assertions = read(facts)
    schema("facts").validate(assertions)
    rows = [case["request"] for case in cases]
    require(
        len({x["category"] for x in cases}) >= 10
        and len({r["input"]["value"] for r in rows}) >= 30,
        "case diversity",
    )
    results = execute(rows)
    science(results, assertions)
    require(
        [r["id"] for r in results if r["status"] == "error"] == ["invalid"],
        "unexpected failures",
    )
    path = Path(tempfile.mkdtemp(dir=local, prefix="candidate-"))
    write(path / "observations.json", results)
    write(
        path / "provenance.json",
        dict(build=read(local / "build.json"), inputs=sha(spec), facts=sha(facts)),
    )
    codes = {r["result"]["idcode"] for r in results if r["status"] == "ok"}
    print(
        path,
        len(rows),
        "cases",
        len(codes),
        "observed identities",
        len(assertions),
        "facts",
    )
    import states

    if agent is None:
        import alkene_traces

        alkene_traces.capture(path)

    command = java("StateTrace")
    if agent:
        command.insert(1, agent)
    return rows, results, states.capture(path, command)


def transport():
    a = read("contracts/request.json")
    bad = query("bad", "inspect", dict(format="smiles", value="C1CC"))
    version = query("v", "version", {})
    batch = query("b", "batch", [bad, a])
    code = query("code", "idcode", a["input"])
    v, b, c = execute([version, batch, code])
    require(
        v["result"] == v["reference"]
        and b["result"][0]["error"] == dict(code="parse_null", javaReturn=None),
        "batch failure",
    )
    m = b["result"][1]["result"]
    require(m["idcode"] == c["result"]["idcode"], "canonical operation")
    decoded = execute([query("d", "decode", dict(format="idcode", value=m["idcode"]))])[
        0
    ]
    require(decoded["result"] == m, "decode round trip")
    denied = loads(
        output(*java("Runner"), input=dump(query("x", "exec", {})) + "\n", timeout=10)
    )
    schema("response").validate(denied)
    require(denied["error"]["code"] == "operation", "allowlist")
    with subprocess.Popen(
        java("Runner"),
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    ) as p:
        p.stdin.write(
            b"{\n\xff\n"
            + b"x" * 65537
            + b"\n"
            + dump(bad).encode()
            + b"\n"
            + dump(a)[:7].encode()
        )
        p.stdin.flush()
        out, err = p.communicate(dump(a)[7:].encode() + b"\n", timeout=30)
    records = list(map(loads, out.splitlines()))
    validator = schema("response")
    for r in records:
        validator.validate(r)
    require(
        not err
        and p.returncode == 0
        and len(records) == 5
        and records[-2:] == b["result"]
        and [r["error"]["code"] for r in records[:3]] == ["json", "utf8", "size"],
        "framing",
    )


def compare(rows, expected, actual):
    validate(rows, expected)
    validate(rows, actual)
    for a, b in zip(expected, actual, strict=True):
        require(dump(a) == dump(b), "drift " + a["id"])


def controls(rows, results):
    before = sha(baseline)
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "mutant.json"
        for key, value in [
            ("idcode", "wrong"),
            ("atoms", 5),
            ("missing", None),
            ("atoms", "6"),
            ("schema", 2),
            ("duplicate", None),
        ]:
            mutant = copy.deepcopy(results)
            if key == "missing":
                mutant.pop()
            elif key == "duplicate":
                mutant[1] = mutant[0]
            elif key == "schema":
                mutant[0][key] = value
            else:
                mutant[0]["result"][key] = value
            write(p, mutant)
            from jsonschema import ValidationError

            try:
                compare(rows, results, read(p))
            except (ValueError, ValidationError):
                print("detected", key, repr(value))
            else:
                raise ValueError("surviving mutant " + key)
            if value == 5:
                try:
                    science(mutant, read(facts))
                except ValueError:
                    pass
                else:
                    raise ValueError("science control")
    require(before == sha(baseline), "baseline edited")
