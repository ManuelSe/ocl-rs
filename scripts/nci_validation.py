"""Separate a successful parse from validation and RDKit sanitization."""

from collections import Counter
from copy import deepcopy
from rdkit import Chem
from common import java, loads, local, output, require, write

SEED = 20261219
DISTANCE = "The distance between two atoms is too close."
VALENCE = "atom valence exceeded"
CHARGE = "unbalanced atom charge"


def check(rows, ids):
    # Pin the first failure, including cases with more than one violated rule.
    expected = [(key, SEED) for key in ids]
    start = expected.index(("2572", SEED))
    expected[start + 1 : start + 1] = [("2572", 1), ("2572", 8947552341793850120)]
    require([(r["id"], r["seed"]) for r in rows] == expected, "order or missing seed")
    for row in rows:
        expected_error = "ok"
        if 0 <= row["closest"] < 0.25:
            expected_error = DISTANCE
        elif row["excess"]:
            expected_error = VALENCE
        elif row["charge"]:
            expected_error = CHARGE
        require(row["status"] == expected_error, "validation order " + row["id"])
    probes = rows[start : start + 3]
    require(len({r["identity"] for r in probes}) == 1, "seed changed identity")
    require([r["status"] for r in probes] == ["ok", "ok", DISTANCE], "layout contrast")
    panel = {r["id"]: r for r in rows if r["seed"] == SEED}
    require(
        Counter(r["status"] for r in panel.values())
        == {"ok": 4786, DISTANCE: 4, VALENCE: 26, CHARGE: 183},
        "seeded validation distribution changed",
    )
    return panel


def validate(path, inputs, failures, answers):
    folder = local / "nci"
    args = java("validation/differential/NciValidation.java", path)
    first = output(*args, timeout=120)
    require(first == output(*args, timeout=120), "validation replay")
    (folder / "validation.jsonl").write_text(first + "\n")
    rows = [loads(line) for line in first.splitlines()]
    ids = [key for _, key in inputs]
    panel = check(rows, ids)
    # Reject equal totals with swapped results and a changed seed-dependent identity.
    for change in ("swap", "identity", "dropped"):
        bad = deepcopy(rows)
        if change == "dropped":
            bad.pop()
        elif change == "identity":
            next(r for r in bad if r["seed"] == 1)["identity"] += "!"
        else:
            a, b = (next(r for r in bad if r["id"] == k) for k in ("3249", "4844"))
            a["status"], b["status"] = b["status"], a["status"]
        try:
            check(bad, ids)
        except ValueError:
            continue
        raise ValueError("missed validation mutation " + change)

    details = {}
    for (smiles, key), answer in zip(inputs, answers, strict=True):
        if key not in failures:
            continue
        raw = Chem.MolFromSmiles(smiles, sanitize=False)
        require(raw is not None, "raw parse " + key)
        problems = Chem.DetectChemistryProblems(raw)
        require(
            problems and all(e.GetType() == "AtomValenceException" for e in problems),
            key,
        )
        elements = sorted(
            raw.GetAtomWithIdx(e.GetAtomIdx()).GetSymbol() for e in problems
        )
        r = panel[key]
        require(
            elements == sorted(a["element"] for a in r["unusual"]), "element " + key
        )
        graph = answer["result"]
        require(
            sorted(a.GetAtomicNum() for a in raw.GetAtoms() if a.GetAtomicNum() > 1)
            == sorted(a["z"] for a in graph["table"] if a["z"] > 1)
            and raw.GetNumBonds() == graph["bonds"]
            and Chem.GetFormalCharge(raw) == sum(a["charge"] for a in graph["table"]),
            "raw graph summary " + key,
        )
        details[key] = dict(status=r["status"], charge=r["charge"], atoms=r["unusual"])
    write(folder / "sanitization.json", details)
    require(
        {k: d["status"] for k, d in details.items()}
        == {
            "2110": "ok",
            "2917": VALENCE,
            "3249": VALENCE,
            "3402": "ok",
            "4563": VALENCE,
            "4650": VALENCE,
            "4651": VALENCE,
            "4844": CHARGE,
        },
        "toolkit differences changed",
    )
    print(len(panel), "seeded validations, two layout probes, three controls rejected")
