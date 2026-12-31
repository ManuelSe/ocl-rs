"""Four explicit ligands at mapped carbons in reaction SMILES."""

import argparse
import re
from collections import Counter
from pathlib import Path
from ccd import dump, partition, require, sha
from grant_stereo import SOURCE, Exclude, scan
from grant_rings import lexical

MARK = re.compile(r"\[C@@?:[0-9]+\]")


def orient(ids, p):
    require(len(ids) == len(set(ids)) == 4 and min(ids) > 0 and p in (1, 2), "tetrahedron")
    n = sum(x > y for i, x in enumerate(ids) for y in ids[i + 1 :])
    return 3 - p if n % 2 else p


def sites(nodes, roles):
    colors = [a["z"] for a in nodes]
    depth = {}
    for step in range(5):
        for i, a in enumerate(nodes):
            if (
                a["id"]
                and a["z"] == "C"
                and not a["h"]
                and not a["charge"]
                and a["marker"]
                and len(a["bonds"]) == 4
                and all(o == 1 for j, o in a["bonds"])
                and len({colors[j] for j, o in a["bonds"]}) == 4
            ):
                depth.setdefault(i, step)
        signatures = [
            (colors[i], tuple(sorted(colors[j] for j, o in a["bonds"])))
            for i, a in enumerate(nodes)
        ]
        ranks = {key: i for i, key in enumerate(sorted(set(signatures)))}
        if len(ranks) == len(set(colors)):
            break
        colors = [ranks[key] for key in signatures]
    result = {}
    for i, d in depth.items():
        a = nodes[i]
        ids = [nodes[j]["id"] for j, o in a["bonds"]]
        if 0 in ids:
            continue
        p = 1 if a["marker"] == "@@" else 2
        # Undo lexical's H-last conversion. There is no virtual H here.
        if roles[a["id"]][2]:
            p = 3 - p
        result[a["id"]] = [sorted(ids), orient(ids, p), d]
    return result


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
    ls, rs = sites(reactants, react), sites(product, prod)
    checked = []
    details = []
    for i in sorted(ls.keys() & rs.keys()):
        if ls[i][0] == rs[i][0]:
            details.append((react[i], prod[i]))
            checked.append([i, ls[i][0], ls[i][1], rs[i][1], max(ls[i][2], rs[i][2])])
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
