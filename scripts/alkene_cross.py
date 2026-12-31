"""Optional independent input check for the twelve mapped reaction fixtures."""

from pathlib import Path
from branched_geometry import parse, directed_relation
from ccd import require
import json


def check(spec, facts):
    cases = json.loads(spec.read_text())["cases"]
    expected = json.loads(facts.read_text())["facts"]
    count = 0
    for case, fact in zip(cases, expected, strict=True):
        require(case["id"] == fact["id"], "case identity")
        for part, role in zip(case["smiles"].split(">>"), ["reactant", "product"], strict=True):
            for text in (part, part.translate(str.maketrans("/\\", "\\/"))):
                graph = parse(text)
                for site in fact["sites"]:
                    relation = directed_relation(
                        graph, site["endpoints"], [site["left"], site["right"]]
                    )[0]
                    require(site[role] == {1: "opposite", 2: "same"}[relation], case["id"])
                    count += 1
    require(count == 56, "assignment count")
    print(count, "independent directional assignments")


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1] / "validation"
    check(root / "specs/alkenes.json", root / "scientific/alkene-facts.json")
