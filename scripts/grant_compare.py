"""Compare Java parity in map order with prior reaction SMILES predictions."""

from collections import Counter
from pathlib import Path
import json
import argparse
from grant_stereo import require, sha, dump, sort_parity


def check_role(role, e, j):
    fields = {}
    for atom in role.split(","):
        k, label, *rest = atom.split(":")
        require(int(k) not in fields, "duplicate map")
        fields[int(k)] = (label, list(map(int, rest)))
    if {k: v[0] for k, v in fields.items()} != dict(e["atoms"]):
        return [("labels", 0)]
    outcome = []
    for site, neighbours, p, q, _ in e["sites"]:
        actual = fields[site][1]
        if len(actual) != 5 or sorted(actual[2:]) != neighbours or actual[1] != 1:
            code = "neighbours"
        elif actual[0] not in (1, 2):
            code = f"missing{actual[0]}"
        elif sort_parity(actual[2:], actual[0]) != (p, q)[j]:
            code = "opposite"
        else:
            code = "match"
        outcome.append((code, site))
    return outcome


def compare(root, obs, out):
    meta = json.loads((root / "manifest.json").read_text())
    require(sha(root / "expected.jsonl") == meta["expectations"], "expectations")
    counts = Counter()
    n = 0
    with obs.open() as lines, (root / "expected.jsonl").open() as cases, out.open(
        "x"
    ) as mismatches:
        for line, case in zip(lines, cases, strict=True):
            e = json.loads(case)
            key, *parts = line.rstrip("\n").split("\t")
            require(int(key) == e["row"], "ID or order")
            n += 1
            if parts[-1].startswith("!"):
                code = parts.pop()
                counts[code] += 1
                print(key, code, file=mismatches, sep="\t")
                require(len(parts) in (0, 2, 4), "failed role")
            else:
                require(len(parts) == 6, "role count")
            for idx, role in enumerate(parts):
                phase = ("separate", "roundtrip", "default")[idx // 2]
                side = ("left", "right")[idx % 2]
                for code, site in check_role(role, e, idx % 2):
                    counts[phase + "/" + side + "/" + code] += 1
                    if code != "match":
                        print(key, phase, side, code, site, file=mismatches, sep="\t")
    require(n == meta["counts"]["selected"], "missing rows")
    result = dict(
        records=n,
        counts=counts,
        observations=sha(obs),
        manifest=sha(root / "manifest.json"),
        differences=sha(out),
        comparator=sha(Path(__file__)),
    )
    out.with_suffix(".json").write_text(dump(result) + "\n")
    print(counts)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "obs", "out"):
        cli.add_argument(name, type=Path)
    compare(**vars(cli.parse_args()))
