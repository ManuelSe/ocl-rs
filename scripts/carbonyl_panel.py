"""Select neutral conventional-valence graphs and count the carbonyl dictionary leaves."""

from collections import Counter
import sys, json
from pathlib import Path
from pubchem_graph import expected
from ccd import dump, require, sha

VALENCE = {1: 1, 6: 4, 7: 3, 8: 2, 9: 1, 16: 2, 17: 1, 35: 1, 53: 1}
GROUP = {7: 0, 8: 1, 16: 2, 9: 3, 17: 3, 35: 3, 53: 3}
PAIRS = {
    (0, 0): 0,
    (0, 1): 1,
    (0, 2): 2,
    (0, 3): 3,
    (1, 1): 4,
    (1, 2): 5,
    (1, 3): 6,
    (2, 2): 8,
    (2, 3): 9,
    (3, 3): 10,
}


def counts(z, edges, *, require_single=True):
    adj = [{} for _ in z]
    for a, b, v in edges:
        require(a != b and b not in adj[a] and v in (1, 2, 3), "bond")
        adj[a][b] = adj[b][a] = v
    if any(sum(row.values()) != VALENCE[num] for num, row in zip(z, adj, strict=True)):
        return None
    groups = Counter()
    for i, row in enumerate(adj):
        if z[i] != 6 or len(row) != 3 or not any(z[j] == 8 and v == 2 for j, v in row.items()):
            continue
        single = [j for j in row if row[j] == 1]
        arms = [j for j in single if z[j] in GROUP]
        if len(arms) == 2:
            key = tuple(sorted(GROUP[z[j]] for j in arms))
            groups[0x280 + PAIRS[key]] += 1
        elif arms:
            arm = arms[0]
            other = next(j for j in single if j != arm)
            bridge = any(
                z[k] in GROUP and bond == 2
                for j in adj[arm]
                if j != i and (not require_single or adj[arm][j] == 1)
                for k, bond in adj[j].items()
            )
            groups[(0x298 if z[other] == 1 else 0x290) + (0 if bridge else 4) + GROUP[z[arm]]] += 1
    return sorted(groups.items())


def collect(path, out):
    meta = json.loads(Path("reports/pubchem.json").read_text())["split"]
    require(sha(path) == meta["development"], "source")
    out.mkdir()
    totals = Counter()
    leaves = Counter()
    with (out / "original.jsonl").open("x") as raw, path.open() as stream, (
        out / "data.jsonl"
    ).open("x") as selected, (out / "expected.jsonl").open("x") as refs:
        for line in stream:
            item = json.loads(line)
            mol = item["mol"]
            if int(mol.split("\n", 4)[3][:3]) > 96:
                totals["size"] += 1
                continue
            if "\nM  RAD" in mol:
                totals["radical"] += 1
                continue
            atoms, bonds = expected(item)
            z = [a[0] for a in atoms]
            if not set(z) <= VALENCE.keys():
                totals["elements"] += 1
                continue
            if any(a[2] for a in atoms):
                totals["charge"] += 1
                continue
            sites = counts(z, bonds)
            if sites is None:
                totals["valence"] += 1
                continue
            totals["positive" if sites else "negative"] += 1
            leaves.update(dict(sites))
            print(dump([item["id"], counts(z, bonds, require_single=False)]), file=raw)
            selected.write(line)
            print(dump([item["id"], sites]), file=refs)
    require(
        totals.total() == meta["records"]["development"] and sha(path) == meta["development"],
        "records",
    )
    result = dict(
        source=sha(path),
        selector=sha(Path(__file__)),
        totals=totals,
        leaves=leaves,
        original=sha(out / "original.jsonl"),
        selected=sha(out / "data.jsonl"),
        expected=sha(out / "expected.jsonl"),
    )
    (out / "manifest.json").write_text(dump(result) + "\n")
    print(totals, leaves, flush=True)


if __name__ == "__main__":
    collect(*map(Path, sys.argv[1:]))
