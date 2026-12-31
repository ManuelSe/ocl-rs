"""Select shared directions and generate one-position edits on one role at a time."""

from collections import Counter
from pathlib import Path
import sys
import branched_grants as br
from grant_stereo import SOURCE, scan, Exclude
from grant_alkenes import table
from ccd import require, partition, sha, dump


def marked(text, nodes):
    marks = br.directions(text, nodes)
    targets = {}
    for a, node in enumerate(nodes):
        for b, w in node["bonds"]:
            key = node["id"], nodes[b]["id"]
            if w != 2 or key[0] >= key[1]:
                continue
            x = br.end(nodes, marks, a, b)
            y = br.end(nodes, marks, b, a)
            if x and y and br.acyclic(nodes, a, b):
                targets[key] = ([x[0], y[0]], 1 if x[1] != y[1] else 2)
    return targets, marks


def variants(text, nodes, marks, keys):
    endpoints = {i: k for k in keys for i in k}
    nmarks = Counter(a for a, b in marks)
    for pos, c in enumerate(text):
        if c not in "/\\":
            continue
        changed = text[:pos] + ("/" if c == "\\" else "\\") + text[pos + 1 :]
        flipped = br.directions(changed, nodes)
        delta = [(a, b) for a, b in marks if a < b and marks[a, b] != flipped[a, b]]
        require(len(delta) == 1, "one direction")
        a, b = delta[0]
        x, y = (endpoints.get(nodes[i]["id"]) for i in (a, b))
        if x and y and x != y and nmarks[a] == nmarks[b] == 1:
            yield pos, changed, sorted((x, y))


def select(text):
    if len(text) > 1200 or " " in text or text.count(">") != 2:
        raise Exclude("scope")
    l, a, r = text.split(">")
    if "." in r or any(t.count("/") + t.count("\\") < 3 for t in [l, r]):
        raise Exclude("roles")
    product = scan(r)
    group, side = partition([n["z"] for n in product])
    if side != "development":
        raise Exclude("reserved")
    reactants = scan(l)
    if a and any(n["id"] for n in scan(a)):
        raise Exclude("agents")
    if len(table(product)) != len(product) or table(product) != table(reactants):
        raise Exclude("maps")
    left, lm = marked(l, reactants)
    right, rm = marked(r, product)
    keys = sorted(k for k in left.keys() & right.keys() if left[k][0] == right[k][0])
    if len(keys) < 2:
        raise Exclude("sites")
    sites = [[list(k), left[k][0], left[k][1], right[k][1]] for k in keys]
    runs = [(text, None, None, [])]
    for role, (s, nodes, marks) in enumerate([(l, reactants, lm), (r, product, rm)]):
        for pos, new, hit in variants(s, nodes, marks, keys):
            runs.append((">".join([l, a, new] if role else [new, a, r]), role, pos, hit))
    if len(runs) == 1:
        raise Exclude("noShared")
    return group, sites, runs


def prepare(source, out):
    require(sha(source) == SOURCE, "grant source")
    out.mkdir(parents=True)
    counts, edits, sizes = Counter(), Counter(), Counter()
    seen, groups = set(), set()
    cases = 0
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
                group, sites, runs = select(s)
            except Exclude as ex:
                counts[str(ex)] += 1
                continue
            groups.add(group)
            counts["selected"] += 1
            sizes[len(sites)] += 1
            for text, role, pos, hit in runs:
                cases += 1
                edits[str(role)] += 1
                print(cases, text, sep="\t", file=inputs)
                print(
                    dump(dict(case=cases, row=i, sites=sites, role=role, pos=pos, hit=hit)),
                    file=refs,
                )
    require(sum(counts.values()) == 1808937 and sha(source) == SOURCE, "complete")
    meta = dict(
        counts=counts,
        cases=cases,
        edits=edits,
        sizes=sizes,
        groups=len(groups),
        source=SOURCE,
        inputs=sha(out / "inputs.tsv"),
        sites=sha(out / "sites.jsonl"),
        selector=sha(Path(__file__)),
        helpers={
            f.__module__: sha(Path(f.__code__.co_filename))
            for f in (scan, table, br.end, partition)
        },
    )
    (out / "manifest.json").write_text(dump(meta) + "\n")
    print(dump(meta))


if __name__ == "__main__":
    prepare(*map(Path, sys.argv[1:]))
