"""Classify dynamic call candidates and record indirect resource dependencies."""

from collections import Counter
from html.parser import HTMLParser
import posixpath
from common import require, up


class HelpLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = set()

    def handle_starttag(self, tag, attrs):
        name = {"link": "href", "img": "src"}.get(tag)
        if name:
            self.links.add(dict(attrs)[name])


def link(resources, target, via, kind, consumers):
    require(target in resources and consumers, "missing resource or consumer " + target)
    row = resources[target]
    dependency = dict(kind=kind, via=via)
    if dependency not in row.setdefault("indirect", []):
        row["indirect"].append(dependency)
    row["consumers"] = sorted(set(row["consumers"]).union(consumers))


def link_indirect(resources, sources):
    prefix = "src/main/resources/"
    required = {
        prefix + "images/" + name + "@2x.png" for name in ("closeButton", "maxButton")
    }
    tables = {
        prefix + "resources/" + name + ".typ"
        for name in ("derep", "drugbank510", "drugbank_nosugar")
    }
    require(required <= resources.keys(), "missing HiDPI image")
    require(tables == {p for p in resources if p.endswith(".typ")}, "atom type tables")
    for path, row in resources.items():
        if path.endswith(".html"):
            links = HelpLinks()
            links.feed((up / path).read_text())
            links.close()
            for name in sorted(links.links):
                target = posixpath.normpath(
                    posixpath.join(posixpath.dirname(path), name)
                )
                link(resources, target, path, "HTML", row["consumers"])
        if path.endswith("@2x.png"):
            base = path.removesuffix("@2x.png") + ".png"
            link(resources, path, base, "HiDPI", resources[base]["consumers"])
        if path.endswith(".typ"):
            loader = "src/main/java/com/actelion/research/chem/AtomTypeList.java"
            require(
                "this.getClass().getResourceAsStream(filename)"
                in sources[loader]["dynamic"],
                "atom type loader changed",
            )
            link(resources, path, loader, "explicit filename", [loader])


targets = {
    "com.actelion.research.chem.io.AbstractParser#load": "file parser",
    "java.lang.Class#forName": "class lookup",
    "java.lang.Class#getResource": "classpath",
    "java.lang.Class#getResourceAsStream": "classpath",
    "java.lang.System#loadLibrary": "native library",
    "java.lang.reflect.Array#newInstance": "array allocation",
    "java.lang.reflect.Constructor#newInstance": "reflective construction",
    "java.util.Properties#load": "properties",
    "javafx.scene.web.WebEngine#load": "web view",
    "javax.xml.parsers.SAXParserFactory#newInstance": "XML provider",
    "smile.math.matrix.Matrix#newInstance": "matrix factory",
    "java.lang.Class#getMethod": "method lookup",
    "java.lang.Class#getConstructor": "constructor lookup",
    "java.lang.Class#getDeclaredField": "field lookup",
    "java.lang.reflect.Method#invoke": "reflective invocation",
    "java.lang.reflect.Field#setAccessible": "reflective access",
}


def classify(source, target):
    key = target.partition("(")[0]
    require(key in targets, f"unclassified call in {source} {target}")
    return targets[key]


def audit(sources, resources):
    kinds = Counter()
    for path, row in sources.items():
        if row["dynamic"]:
            resolved = row["dynamicTargets"]
            require(set(row["dynamic"]) == resolved.keys(), "missing call " + path)
            mapping = {s: classify(path, resolved[s]) for s in row["dynamic"]}
            row["dynamicKinds"] = mapping
            kinds.update(mapping.values())
    link_indirect(resources, sources)
    return dict(sorted(kinds.items()))
