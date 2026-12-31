"""Select substituted acyclic alkene sites with explicit local directions."""

from collections import Counter
from pathlib import Path
import sys
from ccd import partition, require, dump, sha
from grant_stereo import ATOM, OTHER, SOURCE, scan, Exclude
from grant_alkenes import table


def directions(text, nodes):
    # The shared scanner has already checked the branch stack and ring pairs.
    branch = []
    prev = sign = None
    i = pos = 0
    result = {}
    while pos < len(text):
        token = ATOM.match(text, pos)
        if token:
            if sign:
                if prev is None or (prev, 1) not in nodes[i]["bonds"]:
                    raise Exclude("direction")
                result[prev, i] = sign
                result[i, prev] = -sign
            prev = i
            i += 1
            sign = None
        else:
            token = OTHER.match(text, pos)
            op = token.group()
            if sign:
                raise Exclude("direction")
            if op == "(":
                branch.append(prev)
            elif op == ")":
                prev = branch.pop()
            elif op == ".":
                prev = None
            elif op in ("/", "\\"):
                sign = 1 if op == "/" else -1
        pos = token.end()
    if sign or i != len(nodes):
        raise Exclude("direction")
    return result


def acyclic(nodes, a, b):
    seen = {a}
    stack = [i for i, _ in nodes[a]["bonds"] if i != b]
    while stack:
        j = stack.pop()
        if j == b:
            return False
        if j not in seen:
            seen.add(j)
            stack.extend(k for k, _ in nodes[j]["bonds"] if k not in seen)
    return True


def tied_carbons(neighbors):
    counts = set()
    for node in neighbors:
        d = sum(w for _, w in node["bonds"])
        if node["z"] != "C" or node["charge"] or d not in range(1, 5):
            return False
        if node["h"] != {4: None, 3: "H", 2: "H2", 1: "H3"}[d]:
            return False
        counts.add(d)
    return len(counts) == 2


def end(nodes, marks, a, b):
    node = nodes[a]
    if not node["id"] or node["charge"] or node["marker"] or node["z"] != "C":
        return None
    outside = [i for i, w in node["bonds"] if i != b and w == 1]
    if len(outside) != len(node["bonds"]) - 1 or (len(outside), node["h"]) not in {
        (1, "H"),
        (2, None),
    }:
        return None
    groups = [nodes[i] for i in outside]
    refs = [g["id"] for g in groups]
    if 0 in refs or len(set(refs)) != len(refs):
        return None
    if len(groups) == 2 and groups[0]["z"] == groups[1]["z"] and not tied_carbons(groups):
        return None
    # Orient each mark away from the double bond, then to the larger outer map.
    signs = {
        marks[a, i] * (1 if m == max(refs) else -1)
        for i, m in zip(outside, refs)
        if (a, i) in marks
    }
    if len(signs) != 1:
        return None
    return sorted(refs if len(refs) == 2 else [0, *refs]), signs.pop()


def sites(text, nodes):
    marks = directions(text, nodes)
    out = {}
    for a, node in enumerate(nodes):
        for b, order in node["bonds"]:
            if order != 2 or node["id"] >= nodes[b]["id"]:
                continue
            x = end(nodes, marks, a, b)
            y = end(nodes, marks, b, a)
            if x and y and (x[0][0] or y[0][0]) and acyclic(nodes, a, b):
                out[node["id"], nodes[b]["id"]] = ([x[0], y[0]], 1 if x[1] != y[1] else 2)
    return out


def select(text):
    if len(text) > 1200 or " " in text or text.count(">") != 2:
        raise Exclude("scope")
    l, a, r = text.split(">")
    if "." in r or any(t.count("/") + t.count("\\") < 2 for t in [l, r]):
        raise Exclude("roles")
    product = scan(r)
    key, side = partition([n["z"] for n in product])
    if side != "development":
        raise Exclude("reserved")
    reactants = scan(l)
    if a and any(n["id"] for n in scan(a)):
        raise Exclude("agents")
    if len(reactants) > 100 or len(product) > 80:
        raise Exclude("size")
    if len(table(product)) != len(product) or table(product) != table(reactants):
        raise Exclude("maps")
    left, right = sites(l, reactants), sites(r, product)
    shared = [
        [list(pair), left[pair][0], left[pair][1], right[pair][1]]
        for pair in sorted(left.keys() & right.keys())
        if left[pair][0] == right[pair][0]
    ]
    if not shared:
        raise Exclude("local")
    return dict(group=key, sites=shared)


def prepare(source, out):
    require(sha(source) == SOURCE, "grants source")
    counts = Counter()
    types = Counter()
    sizes = Counter()
    seen = set()
    groups = set()
    out.mkdir(parents=True)
    with source.open() as data, (out / "inputs.tsv").open("x") as inputs, (
        out / "sites.jsonl"
    ).open("x") as refs:
        require(next(data).startswith("ReactionSmiles\t"), "header")
        for i, row in enumerate(data, 1):
            s = row.split("\t", 1)[0]
            if "/" not in s and "\\" not in s:
                counts["noMarks"] += 1
                continue
            if s in seen:
                counts["duplicate"] += 1
                continue
            seen.add(s)
            try:
                e = select(s)
            except Exclude as ex:
                counts[str(ex)] += 1
                continue
            counts["selected"] += 1
            groups.add(e["group"])
            sizes[len(e["sites"])] += 1
            for _, ends, a, b in e["sites"]:
                types[("tri" if any(0 in end for end in ends) else "tetra") + str(a) + str(b)] += 1
            print(i, s, sep="\t", file=inputs)
            print(dump(dict(row=i, **e)), file=refs)
    require(sum(counts.values()) == 1808937 and sha(source) == SOURCE, "complete")
    meta = dict(
        counts=counts,
        groups=len(groups),
        sizes=sizes,
        types=types,
        source=SOURCE,
        inputs=sha(out / "inputs.tsv"),
        sites=sha(out / "sites.jsonl"),
        selector=sha(Path(__file__)),
        scanner=sha(Path(scan.__code__.co_filename)),
        maps=sha(Path(table.__code__.co_filename)),
    )
    (out / "manifest.json").write_text(dump(meta) + "\n")
    print(dump(meta))


if __name__ == "__main__":
    prepare(*map(Path, sys.argv[1:]))
