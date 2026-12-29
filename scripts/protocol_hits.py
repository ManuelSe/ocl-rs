"""Attribute protocol runs separately from JUnit test windows."""
import xml.etree.ElementTree as ET
from tempfile import TemporaryDirectory
import checks
import states
from common import Path, dump, jar, java, loads, output, read, require, run
from metrics import jacoco


def measure(name, targets):
    agent = jacoco("agent", "runtime", "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b")
    cli = jacoco("cli", "nodeps", "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3")
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        binary = tmp / "hits.exec"
        xml = tmp / "coverage.xml"
        selected = ":".join(sorted({k.split("#")[0] for k in targets}))
        cmd = java(name)
        cmd.insert(1, f"-javaagent:{agent}=destfile={binary},includes={selected}")
        if name == "Runner":
            rows = [case["request"] for case in read(checks.spec)]
            reference = read(checks.baseline)
            codes = [r["result"]["idcode"] for r in reference if r["status"] == "ok"]
            rows.extend(checks.query(f"decode-{i}", "decode", dict(format="idcode", value=code))
                        for i,code in enumerate(codes))
            raw = output(*cmd, input="".join(dump(r) + "\n" for r in rows), timeout=60)
            results = [loads(line) for line in raw.splitlines()]
            checks.validate(rows, results)
            require(reference == results[:len(reference)], "runner output changed")
            require([r["result"]["idcode"] for r in results[len(reference):]] == codes,
                    "decode identity")
        else:
            require(name == "StateTrace", "unknown protocol")
            states.capture(tmp, cmd)
            require((tmp/"states.jsonl").read_bytes() == states.baseline.read_bytes(), "trace changed")
        run("java", "-Xmx512m", "-jar", cli, "report", binary,
            "--classfiles", jar, "--xml", xml, timeout=60)
        hits = set()
        for cls in ET.parse(xml).iter("class"):
            owner = cls.get("name").replace("/", ".")
            for method in cls.findall("method"):
                counter = method.find("counter[@type='METHOD']")
                if counter is not None and int(counter.get("covered")):
                    hits.add(owner + "#" + method.get("name") + method.get("desc"))
        return sorted(targets & hits)
