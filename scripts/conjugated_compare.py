"""Verify the scope of each edit and test both changed and retained geometries."""

from collections import Counter
from pathlib import Path
import json, sys
from rdkit import rdBase
import branched_geometry as geo
import branched_compare as bc
from ccd import sha, require


def validate(selection):
    meta = json.loads((selection / "manifest.json").read_text())
    a, b = selection / "inputs.tsv", selection / "sites.jsonl"
    require((sha(a), sha(b)) == (meta["inputs"], meta["sites"]), "selection")
    rows = []
    last = 0
    sizes = Counter()
    for n, (raw, line) in enumerate(
        zip(a.read_text().splitlines(), b.read_text().splitlines(), strict=True), 1
    ):
        number, text = raw.split("\t")
        r = json.loads(line)
        require(int(number) == r["case"] == n, "sequence")
        parts = text.split(">")
        require(len(parts) == 3, "roles")
        sides = parts[::2]
        role = r["role"]
        pos = r["pos"]
        hit = r["hit"]
        keys = [x[0] for x in r["sites"]]
        require(
            len(keys) >= 2 and keys == sorted(keys) and len(set(map(tuple, keys))) == len(keys),
            "sites",
        )
        if role is None:
            require(last < r["row"] and pos is None and hit == [], "source")
            last = r["row"]
            sizes[len(keys)] += 1
            base = parts
            targets = r["sites"]
            edits = set()
        else:
            require(last == r["row"] and role in (0, 1) and r["sites"] == targets, "parent")
            require(0 <= pos < len(sides[role]) and (role, pos) not in edits, "distinct")
            edits.add((role, pos))
            test = parts.copy()
            src = test[2 * role]
            require(src[pos] in "/\\", "mark")
            test[2 * role] = src[:pos] + ("/" if src[pos] == "\\" else "\\") + src[pos + 1 :]
            require(test == base, "edit extent")
            require(len(hit) == 2 and hit[0] < hit[1] and all(k in keys for k in hit), "targets")
        rows.append((r, sides))
    require(
        len(rows) == meta["cases"]
        and sum(sizes.values()) == meta["counts"]["selected"]
        and {str(k): v for k, v in sizes.items()} == meta["sizes"],
        "counts",
    )
    return meta, rows


def expected(row, side, pair, parity):
    if row["role"] is None:
        return "original", parity
    if side != row["role"]:
        return "otherRole", parity
    if pair in row["hit"]:
        return "inverted", 3 - parity
    return "otherSite", parity


def check(rows, java=None):
    counts = Counter()
    failed = []
    totals = Counter()
    for (row, sides), raw in zip(
        rows, java if java is not None else [None] * len(rows), strict=True
    ):
        if raw is not None:
            case, *fields = raw.split("\t")
            require(int(case) == row["case"] and len(fields) == 20, "capture order")
        else:
            fields = [None] * 4
        for i, field in enumerate(fields):
            side = i % 2
            if raw is not None:
                flipped = i >= 10
                stage = bc.STAGES[(i // 2) % 5]
                got = bc.decode(field)
            else:
                flipped = i >= 2
                stage = "rdkit"
                text = sides[side]
                graph = geo.parse(text.translate(str.maketrans("/\\", "\\/")) if flipped else text)
            for pair, ends, l, r in row["sites"]:
                kind, want = expected(row, side, pair, [l, r][side])
                if raw is not None:
                    result = bc.verdict(got.get(tuple(pair)), ends, want)
                else:
                    actual = geo.directed_relation(graph, pair, ends)[0]
                    result = "matched" if actual == want else "inverted"
                counts[(kind + "-" + result)] += 1
                totals[stage] += 1
                if result != "matched":
                    failed.append(dict(case=row["case"], field=i, pair=pair, reason=result))
    return dict(counts=counts, totals=totals, failures=failed)


def compare(selection, captures, probe):
    meta, rows = validate(selection)
    results = {"rdkit": check(rows)}
    for build in ["pin", "master", "combined"]:
        a, b = [captures / f"{build}-{flag}.tsv" for flag in ("ea", "da")]
        require(sha(a) == sha(b), "assertion modes")
        results[build] = dict(digest=sha(a), **check(rows, a.read_text().splitlines()))
    return dict(
        selection=meta,
        rdkit=rdBase.rdkitVersion,
        probe=sha(probe),
        reader=sha(Path(__file__)),
        java=sha(Path(bc.__file__)),
        independent=sha(Path(geo.__file__)),
        results=results,
    )


if __name__ == "__main__":
    result = compare(*map(Path, sys.argv[1:]))
    print(json.dumps(result, indent=2, sort_keys=True))
    if any(r["failures"] for r in result["results"].values()):
        sys.exit(1)
