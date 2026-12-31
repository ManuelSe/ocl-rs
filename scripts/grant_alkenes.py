"""Read directed bonds on mapped CH=CH sites in the public grants file."""

import argparse
from collections import Counter
from pathlib import Path
import re
from grant_stereo import SOURCE, Exclude, scan, partition, require, sha, dump

# Adjacent dienes share a slash. Consume none of the match.
BOND = re.compile(r"(?=([/\\])\[CH:([1-9][0-9]*)\]=\[CH:([1-9][0-9]*)\]([/\\]))")


def labels(s):
    result = {}
    for before, a, b, after in BOND.findall(s):
        pair = tuple(sorted((int(a), int(b))))
        if pair in result:
            raise Exclude("repeated")
        result[pair] = 1 if before == after else 2
    return result


def table(nodes):
    result = {}
    for node in nodes:
        if node["id"]:
            if node["id"] > 999 or node["id"] in result:
                raise Exclude("maps")
            result[node["id"]] = node["z"]
    return result


def adjacent(pair, nodes):
    by_map = {n["id"]: n for n in nodes if n["id"]}
    result = []
    for u, v in (pair, pair[::-1]):
        centre = by_map[u]
        nbrs = [(nodes[i], o) for i, o in centre["bonds"]]
        if len(nbrs) != 2 or not any(n["id"] == v and o == 2 for n, o in nbrs):
            return None
        outer = [n for n, o in nbrs if o == 1 and n["id"] and n["id"] != v]
        if len(outer) != 1:
            return None
        result.append(outer[0]["id"])
    if len(set(result)) != 2:
        return None
    # Remove the middle edge and test reachability to exclude cyclic alkenes.
    index = {n["id"]: i for i, n in enumerate(nodes)}
    a, b = (index[k] for k in pair)
    visited = {a}
    pending = [j for j, _ in nodes[a]["bonds"] if j != b]
    while pending:
        i = pending.pop()
        if i == b:
            return None
        if i not in visited:
            visited.add(i)
            pending.extend(j for j, _ in nodes[i]["bonds"] if j not in visited)
    return result


def select(s):
    if len(s) > 1200 or s.count(">") != 2 or " " in s:
        raise Exclude("scope")
    l, a, r = s.split(">")
    x, y = labels(l), labels(r)
    if not x.keys() & y.keys() or "." in r:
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
    checked = []
    for pair in sorted(x.keys() & y.keys()):
        left = adjacent(pair, reactants)
        if left and left == adjacent(pair, product):
            checked.append([list(pair), left, x[pair], y[pair]])
    if not checked:
        raise Exclude("adjacency")
    return dict(group=key, sites=checked)


def prepare(source, out):
    require(sha(source) == SOURCE, "grants source")
    counts = Counter()
    types = Counter()
    sizes = Counter()
    seen = set()
    groups = set()
    out.mkdir(parents=True)
    with source.open() as data, (out / "inputs.tsv").open("x") as inputs, (
        out / "expected.jsonl"
    ).open("x") as refs:
        require(next(data).startswith("ReactionSmiles\t"), "header")
        for i, row in enumerate(data, 1):
            s = row.split("\t", 1)[0]
            if not BOND.search(s):
                counts["noBond"] += 1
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
            for _, _, a, b in e["sites"]:
                types["-EZ"[a] + "-EZ"[b]] += 1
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
        expectations=sha(out / "expected.jsonl"),
        selector=sha(Path(__file__)),
        scanner=sha(Path(__file__).with_name("grant_stereo.py")),
    )
    (out / "manifest.json").write_text(dump(meta) + "\n")
    print(counts, sizes, types)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "out"):
        cli.add_argument(name, type=Path)
    prepare(**vars(cli.parse_args()))
