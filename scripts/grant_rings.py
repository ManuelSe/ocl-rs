"""Mapped methines at the opening or closing digit of a written ring."""

import argparse
from collections import Counter
from pathlib import Path

from ccd import dump, partition, require, sha
from grant_stereo import ATOM, OTHER, MARK, SOURCE, Exclude, scan, sites


def lexical(text):
    nodes = scan(text)
    # Assign one token position to each neighbour. For a ring bond the
    # two endpoint positions are independent and may precede branches.
    starts = []
    rings = {}
    order = {}
    labels = Counter()
    branch = []
    pos = 0
    current = None
    while pos < len(text):
        token = ATOM.match(text, pos)
        if token:
            current = len(starts)
            starts.append(pos)
        else:
            token = OTHER.match(text, pos)
            value = token.group()
            if value == "(":
                branch.append(current)
            elif value == ")":
                current = branch.pop()
            elif value[0].isdigit() or value[0] == "%":
                if value in rings:
                    other, opening = rings.pop(value)
                    order[current, other] = pos
                    order[other, current] = opening
                    labels[other, "open"] += 1
                    labels[current, "close"] += 1
                else:
                    rings[value] = (current, pos)
        pos = token.end()
    require(len(starts) == len(nodes) and not rings, "token order")
    roles = {}
    for i, node in enumerate(nodes):
        require(node["ring"] == bool(labels[i, "open"] + labels[i, "close"]), "ring endpoints")
        if node["id"] and node["marker"]:
            roles[node["id"]] = (labels[i, "open"], labels[i, "close"], node["first"])
        node["bonds"].sort(key=lambda pair: order.get((i, pair[0]), starts[pair[0]]))
        if node["first"] and node["marker"]:
            node["marker"] = "@" if node["marker"] == "@@" else "@@"
        # The ordinary methine rules can now be used in the common H-last frame.
        node["first"] = node["ring"] = False
    return nodes, roles


def select(s):
    if len(s) > 1200 or s.count(">") != 2 or " " in s:
        raise Exclude("scope")
    l, a, r = s.split(">")
    if not MARK.search(l) or not MARK.search(r) or "." in r:
        raise Exclude("roles")
    product, prod = lexical(r)
    key, side = partition([n["z"] for n in product])
    if side != "development":
        raise Exclude("reserved")
    reactants, react = lexical(l)
    if a and any(n["id"] for n in scan(a)):
        raise Exclude("agents")
    if len(reactants) > 100 or len(product) > 80:
        raise Exclude("size")

    def mapping(nodes):
        m = [(n["id"], n["z"]) for n in nodes if n["id"]]
        if len(dict(m)) != len(m) or any(k > 999 for k, _ in m):
            raise Exclude("maps")
        return dict(m)

    left, right = mapping(reactants), mapping(product)
    if len(right) != len(product) or left != right:
        raise Exclude("maps")
    ls, rs = sites(reactants), sites(product)
    checked = []
    details = []
    for i in sorted(ls.keys() & rs.keys()):
        if ls[i][0] == rs[i][0] and any(react[i][:2] + prod[i][:2]):
            details.append((react[i], prod[i]))
            checked.append([i, ls[i][0], ls[i][1], rs[i][1], min(ls[i][2], rs[i][2])])
    if not checked:
        raise Exclude("local")
    return dict(group=key, atoms=sorted(right.items()), sites=checked, details=details)


def prepare(source, out):
    require(sha(source) == SOURCE, "grants bytes")
    out.mkdir(parents=True)
    seen = set()
    counts = Counter()
    groups = set()
    patterns = Counter()
    changes = Counter()
    with source.open() as data, (out / "inputs.tsv").open("x") as inputs, (
        out / "expected.jsonl"
    ).open("x") as refs:
        require(next(data).startswith("ReactionSmiles\t"), "header")
        for i, row in enumerate(data, 1):
            s = row.split("\t", 1)[0]
            if not MARK.search(s):
                counts["noMarker"] += 1
                continue
            if s in seen:
                counts["duplicate"] += 1
                continue
            seen.add(s)
            try:
                case = select(s)
            except Exclude as ex:
                counts[str(ex)] += 1
                continue
            groups.add(case["group"])
            for left, right in case.pop("details"):
                patterns["".join(str(int(v)) for v in left + right)] += 1
            counts["selected"] += 1
            for _, _, p, q, z in case["sites"]:
                changes[("same" if p == q else "opposite") + str(z)] += 1
            print(i, s, sep="\t", file=inputs)
            print(dump(dict(row=i, **case)), file=refs)
    require(sum(counts.values()) == 1808937 and sha(source) == SOURCE, "rows")
    meta = dict(
        source=SOURCE,
        selector=sha(Path(__file__)),
        counts=counts,
        groups=len(groups),
        changes=changes,
        patterns=patterns,
        inputs=sha(out / "inputs.tsv"),
        expectations=sha(out / "expected.jsonl"),
    )
    (out / "manifest.json").write_text(dump(meta) + "\n")
    print(counts, changes)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("out", type=Path)
    prepare(**vars(cli.parse_args()))
