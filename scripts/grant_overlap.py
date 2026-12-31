"""Count exposure to reserved CCD compositions without reading reserved structures."""

from collections import Counter, defaultdict
import json
from pathlib import Path
import sys
from rdkit import Chem, rdBase
from corpus_overlap import family, fingerprint, membership, require
from grant_stereo import SOURCE, scan

REPORTS = Path("reports")
PANELS = (
    "grant-transit",
    "grant-graphs",
    "grant-alkenes",
    "grant-four",
    "branched-grants",
    "conjugated",
)


def report(name):
    return json.loads((REPORTS / (name + ".json")).read_bytes())


def selected(paths):
    data = {}
    origin = defaultdict(set)
    for name, path in zip(PANELS, paths, strict=True):
        meta = report(name)["panel" if name == "grant-four" else "selection"]
        file = path / "inputs.tsv"
        require(fingerprint(file) == meta["inputs"], "changed " + name)
        info = None
        if name == "conjugated":
            aux = path / "sites.jsonl"
            require(fingerprint(aux) == meta["sites"], "edits")
            info = list(map(json.loads, aux.read_text().splitlines()))
        rows = file.read_text().splitlines()
        if info is not None:
            require(len(rows) == len(info), "case counts")
        for j, line in enumerate(rows):
            key, s = line.split("\t")
            n = int(key)
            if info is not None:
                row = info[j]
                require(n == row["case"], "case order")
                if row["role"] is not None:
                    continue
                n = row["row"]
            require(name not in origin[n] and data.setdefault(n, s) == s, "shared row")
            origin[n].add(name)
    return data, origin


def check_source(data, source):
    require(fingerprint(source) == SOURCE, "grant file")
    seen = set()
    with source.open() as f:
        next(f)
        for n, row in enumerate(f, 1):
            if n in data:
                require(row.split("\t", 1)[0] == data[n], "source identity")
                seen.add(n)
    require(seen == data.keys(), "missing source row")


def key(text):
    symbols = [a["z"] for a in scan(text)]
    m = Chem.MolFromSmiles(text, sanitize=False)
    require(
        m is not None and [a.GetSymbol() for a in m.GetAtoms()] == symbols, "independent tokens"
    )
    return family(symbols)


def weight(reserved, keys):
    covered = reserved.keys() & keys
    return dict(families=len(covered), rows=sum(reserved[k] for k in covered))


def pubchem(paths):
    intervals = report("pubchem-intervals")
    splits = [report("pubchem")["split"]] + [
        intervals["shards"][str(i)]["split"] for i in range(25, 151, 25)
    ]
    groups = {"development": Counter(), "holdout": Counter()}
    prev = 0
    for path, meta in zip(paths, splits, strict=True):
        require(fingerprint(path) == meta["manifest"], "PubChem manifest")
        with path.open() as f:
            for line in f:
                cid, code, side, _ = line.rstrip("\n").split("\t")
                require(int(cid) > prev, "CID order")
                prev = int(cid)
                require(side == ("development" if int(code, 16) % 5 else "holdout"), "partition")
                groups[side][code] += 1
    require(
        {k: len(v) for k, v in groups.items()} == intervals["groupsIncludingInitial"],
        "interval groups",
    )
    return groups["holdout"]


def earlier(meta):
    local = Path("reports/local")
    panel = set()
    for name, suffix in [
        ("chains", "chains-11/inputs.smi"),
        ("alkanes", "alkanes-18-10/parents.csv"),
        ("nci", "nci/first_5K.smi"),
    ]:
        file = local / suffix
        require(fingerprint(file) == meta["inputs"][name], "changed " + name)
        with file.open() as f:
            if name == "chains":
                panel.update(family(line.strip()) for line in f)
            elif name == "alkanes":
                panel.update(family("C" * n) for n in {line.count(",") + 1 for line in f})
            else:
                for line in f:
                    m = Chem.MolFromSmiles(line.split()[0], sanitize=False)
                    require(m is not None, "NCI")
                    panel.add(
                        family(
                            "X" if a.GetAtomicNum() == 0 else a.GetSymbol() for a in m.GetAtoms()
                        )
                    )
    return panel


def strata(reserve, prior, new):
    keys = reserve.keys()
    groups = {
        "previousOnly": keys & (prior - new),
        "both": keys & prior & new,
        "grantOnly": keys & (new - prior),
        "neither": keys - prior - new,
    }
    out = {k: weight(reserve, g) for k, g in groups.items()}
    require(sum(v["rows"] for v in out.values()) == reserve.total(), "stratum weights")
    return out


def run(split, source, *paths):
    meta = report("corpus-overlap")
    require(fingerprint(split) == meta["inputs"]["split"], "split")
    with split.open() as f:
        groups, _ = membership(f)
    reserve = groups["holdout"]
    pub = pubchem(paths[len(PANELS) :])
    prior = earlier(meta)
    require(weight(reserve, prior) == dict(families=282, rows=3104), "previous overlap")
    data, origin = selected(paths[: len(PANELS)])
    check_source(data, source)
    observed = set()
    fragments = Counter()
    matches = Counter()
    touched = defaultdict(set)
    per_role = defaultdict(set)
    panels = defaultdict(set)
    for n, s in data.items():
        for role, text in zip(("reactant", "agent", "product"), s.split(">"), strict=True):
            if text:
                for fragment in text.split("."):
                    code = key(fragment)
                    observed.add(code)
                    fragments[role] += 1
                    if role == "product":
                        require(int(code, 16) % 5 != 0, "reserved product")
                    if code in reserve:
                        touched[n].add(role)
                        matches[role] += 1
                        per_role[role].add(code)
                        for p in origin[n]:
                            panels[p].add(code)
    keys = set().union(*per_role.values())
    require(len(data) == len(set(data.values())), "duplicate string")
    return dict(
        ccd=strata(reserve, prior, observed),
        pubchem=strata(pub, prior, observed),
        rows=len(data),
        uniqueStrings=len(set(data.values())),
        fragments=fragments,
        sources=Counter(q for p in origin.values() for q in p),
        intersections=Counter("+".join(sorted(p)) for p in origin.values()),
        exposedRows=Counter("+".join(sorted(v)) for v in touched.values()),
        exposedFragments=matches,
        combined=weight(reserve, keys),
        roles={k: weight(reserve, per_role[k]) for k in fragments},
        panels={k: weight(reserve, panels[k]) for k in PANELS},
        rdkit=rdBase.rdkitVersion,
        split=fingerprint(split),
        grants=SOURCE,
        checker=fingerprint(Path(__file__)),
        inputs={
            name: fingerprint(REPORTS / (name + ".json"))
            for name in (*PANELS, "corpus-overlap", "pubchem", "pubchem-intervals")
        },
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), sort_keys=True, indent=2))
