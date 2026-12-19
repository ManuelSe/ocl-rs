"""Collect executed JaCoCo lines and branches, distinct from source call sites."""

import urllib.request
import xml.etree.ElementTree as ET
from common import (
    Path,
    local,
    jar,
    read,
    require,
    sha,
    run,
    write,
    java,
    output,
    loads,
    pilot,
    lock,
)


def jacoco(name, kind, digest):
    file = Path(f".cache/org.jacoco.{name}-0.8.13-{kind}.jar")
    if not file.exists():
        urllib.request.urlretrieve(
            f"https://repo.maven.apache.org/maven2/org/jacoco/org.jacoco.{name}/0.8.13/{file.name}",
            file,
        )
    require(sha(file) == digest, "JaCoCo checksum " + name)
    return file.absolute()


execution = local / "jacoco.exec"


def instrument():
    agent = jacoco(
        "agent",
        "runtime",
        "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b",
    )
    execution.unlink(missing_ok=True)
    return f"-javaagent:{agent}=destfile={execution.absolute()},includes=com.actelion.research.chem.*:org.openmolecules.*"


def report():
    cli = jacoco(
        "cli",
        "nodeps",
        "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3",
    )
    xml = local / "jacoco.xml"
    run("java", "-jar", cli, "report", execution, "--classfiles", jar, "--xml", xml)
    results = {}
    for c in ET.parse(xml).iter("class"):
        name = c.get("name").replace("/", ".")
        if name not in read_scope:
            continue
        counters = {}
        for counter in c.findall("counter"):
            key = counter.get("type")
            if key in ["LINE", "BRANCH", "METHOD"]:
                n = int(counter.get("covered"))
                counters[key] = [n, n + int(counter.get("missed"))]
        require(counters["LINE"][0] > 0, "no coverage " + name)
        results[name] = counters
    require(set(results) == read_scope, "missing class")
    write(
        local / "metrics.json",
        dict(jar=sha(jar), pin=lock["sha"], jacoco="0.8.13", classes=results),
    )
    print(results)


read_scope = {
    "com.actelion.research.chem." + n
    for n in "Molecule ExtendedMolecule StereoMolecule SmilesParser Canonizer RingCollection IDCodeParser IDCodeParserWithoutCoordinateInvention MolfileCreator MolfileV3Creator MolfileParser io.SDFileParser SSSearcher reaction.Reaction reaction.ReactionEncoder descriptor.DescriptorHandlerLongFFP512 prediction.CLogPPredictor prediction.SolubilityPredictor conf.BondAngleSet forcefield.mmff.ForceFieldMMFF94 phesa.PheSAAlignment phesa.ShapeVolume docking.receptorpharmacophore.NegativeReceptorImage AbstractDepictor SVGDepictor Depictor2D docking.ScoringTask docking.scoring.plp.PLPTerm conf.SymmetryCorrectedRMSDCalculator".split()
}


read_scope.add("org.openmolecules.chem.conf.gen.ConformerGenerator")


def mappings(api=None):
    tests = loads(output(*java("Evidence", pilot / "src")))
    if api is None:
        api = read("inventory/generated.json")["api"]
    ids = set().union(*tests.values())
    require(ids <= api.keys(), "unresolved Java targets " + str(ids - api.keys()))
    return tests


def check_tests(cases):
    actual = [c.get("classname") + "." + c.get("name") for c in cases]
    calls = mappings()
    require(
        calls == read("inventory/test-api.json"),
        "stale test mapping, review and run inventory",
    )
    expected = set(calls) - {"Runner.main", "StateTrace.main"}
    require(
        set(actual) == expected and len(actual) == len(expected),
        "missing, duplicate or unclassified tests " + str(set(actual) ^ expected),
    )
    gate = read("validation/gate.json")
    require(
        gate["gate"] == "CLOSED"
        and gate["pin"] == lock["sha"]
        and len(gate["missing"]) == 6,
        "invalid gate evidence",
    )
    deviations = read("validation/deviations/open.json")
    require(
        {d["id"] for d in deviations}
        == set(gate["unresolved"])
        == {
            "graph-001",
            "graph-002",
            "search-001",
            "reaction-001",
            "shape-001",
            "shape-002",
            "depiction-001",
        }
        and len(deviations) == len(gate["unresolved"]) == 7,
        "review discrepancy registry",
    )
    for d in deviations:
        require(
            d["test"] in expected
            and d["control"] in expected
            and d["pin"] == lock["sha"]
            and Path(d["evidence"]).is_file()
            and d["status"] == "pending-maintainer-review",
            "unresolved deviation record",
        )
