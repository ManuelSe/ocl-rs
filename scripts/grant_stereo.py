"""Select patent reaction SMILES with explicit, locally distinguishable mapped methines."""

from collections import Counter
import argparse
from pathlib import Path
import re

from ccd import partition, require, dump, sha

SOURCE = "5e91117efdb228642647ff26fc5f41b8babf544ca60b2967d76adf243352b626"
MARK = re.compile(r"\[C@@?H:[0-9]+\]")
ATOM = re.compile(
    r"\[(Cl|Br|[BCNOFPSI])(@@?)?(H[0-9]?)?([+-][0-9]?)?(?::([1-9][0-9]*))?\]|(Cl|Br|[BCNOFPSI])"
)
OTHER = re.compile(r"%[0-9][0-9]|[0-9()=#./\\-]")


class Exclude(Exception):
    pass


def scan(text):
    # Use lexical neighbour order only at atoms without a ring label.
    # The opening end is connected at closure, so mark both ends ineligible.
    nodes = []
    rings = {}
    chain = []
    current = None
    op = 1
    pos = 0
    while pos < len(text):
        token = ATOM.match(text, pos)
        if token:
            element, marker, h, charge, number, simple = token.groups()
            number = int(number or 0)
            node = dict(
                z=element or simple,
                id=number,
                h=h,
                marker=marker,
                charge=charge,
                bonds=[],
                ring=False,
                first=current is None,
            )
            if current is not None:
                node["bonds"].append((current, op))
                nodes[current]["bonds"].append((len(nodes), op))
            current = len(nodes)
            nodes.append(node)
            op = 1
        else:
            token = OTHER.match(text, pos)
            if not token or current is None:
                raise Exclude("syntax")
            t = token.group()
            if t == "(":
                chain.append(current)
            elif t == ")":
                if not chain:
                    raise Exclude("syntax")
                current = chain.pop()
            elif t == ".":
                if rings or chain:
                    raise Exclude("syntax")
                current = None
            elif t in ("=", "#", "/", "\\", "-"):
                op = {"=": 2, "#": 3}.get(t, 1)
            else:
                nodes[current]["ring"] = True
                if t in rings:
                    other, order = rings.pop(t)
                    nodes[current]["bonds"].append((other, max(order, op)))
                    nodes[other]["bonds"].append((current, max(order, op)))
                else:
                    rings[t] = (current, op)
                op = 1
        pos = token.end()
    if chain or rings or current is None:
        raise Exclude("syntax")
    return nodes


def sort_parity(order, p):
    require(len(order) == len(set(order)) == 3, "neighbours")
    n = sum(x > y for i, x in enumerate(order) for y in order[i + 1 :])
    return 3 - p if n % 2 else p


def sites(nodes):
    result = {}
    for node in nodes:
        if (
            not node["id"]
            or node["z"] != "C"
            or node["h"] != "H"
            or node["charge"]
            or not node["marker"]
            or node["ring"]
            or node["first"]
            or len(node["bonds"]) != 3
            or any(o != 1 for _, o in node["bonds"])
        ):
            continue
        nbr = [nodes[i] for i, o in node["bonds"]]
        ids = [n["id"] for n in nbr]
        if 0 in ids or len(set(ids)) != 3:
            continue
        # Heavy neighbour count (with bond multiplicity) can distinguish two
        # otherwise identical neutral carbons. Reject all other first-shell ties.
        labels = [n["z"] for n in nbr]
        if len(set(labels)) < 3:
            if any(k != "C" and v > 1 for k, v in Counter(labels).items()):
                continue
            carbons = [n for n in nbr if n["z"] == "C"]
            degree = [sum(o for _, o in n["bonds"]) for n in carbons]
            if len(degree) != len(set(degree)) or any(n["charge"] for n in carbons):
                continue
            if any(
                n["h"] != (None if d == 4 else "H" if d == 3 else "H" + str(4 - d))
                for n, d in zip(carbons, degree)
            ):
                continue
        p = sort_parity(ids, 1 if node["marker"] == "@@" else 2)
        result[node["id"]] = [sorted(ids), p, len(set(labels))]
    return result


def select(s):
    if len(s) > 1200 or s.count(">") != 2 or " " in s:
        raise Exclude("scope")
    l, a, r = s.split(">")
    if not MARK.search(l) or not MARK.search(r) or "." in r:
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
    for i in sorted(ls.keys() & rs.keys()):
        if ls[i][0] == rs[i][0]:
            checked.append([i, ls[i][0], ls[i][1], rs[i][1], min(ls[i][2], rs[i][2])])
    if not checked:
        raise Exclude("local")
    return dict(group=key, atoms=sorted(right.items()), sites=checked)


def prepare(source, out):
    require(sha(source) == SOURCE, "grants bytes")
    out.mkdir(parents=True)
    seen = set()
    counts = Counter()
    groups = set()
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
