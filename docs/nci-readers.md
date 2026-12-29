# A third reader for the NCI development records

The [original comparison](chains.md#nci-development-panel) kept eight
records open after RDKit rejected their valences during sanitization.
Indigo 1.49.0 loaded all 4,999 inputs. Its molecule and per-atom
bad-valence checks both flagged record 4563 alone, identifying the
oxygen atoms at zero-based positions 2 and 3. The OCL validation
step also reported excess valence on that record.

| First result of OCL validate among the eight | Records | Flagged by Indigo |
|---|---|---|
| Atom valence exceeded | 2917, 3249, 4563, 4650, 4651 | 4563 |
| Unbalanced charge | 4844 | None |
| Passed | 2110, 3402 | None |

Indigo and RDKit with sanitization disabled agreed on the ordered
sequence of atomic numbers and formal charges and on the multiset of
undirected bond endpoints on every record. Compare the more limited
fields available in OCL's inspect output separately. Heavy atom labels
including charge, net charge and bond count agreed in every case.
A [separate comparison](nci-edges.md) checks all three readers
against the written bond orders and atom positions. Aromaticity,
implicit hydrogen counts and stereo remain outside these checks. No toolkit vote resolves the chemical interpretation
of the eight structures. The holdout is untouched.

## Local replay

Use Python 3.12 with RDKit 2025.09.3 and epam.indigo 1.49.0. First
regenerate the local panel with [nci.py](../scripts/nci.py) after the
Java build. Run the following from the repository root with assertions
enabled. The driver checks the source digest and pin, preserves the
raw data locally and repeats the comparison with reversed record order
in a fresh Indigo session. The final checks replace a label, a charge
and an edge to exercise the comparator.

```python
import hashlib
import json
from pathlib import Path

from indigo import Indigo
from rdkit import Chem, rdBase

if not __debug__:
    raise RuntimeError("Assertions required")
root = Path("reports/local/nci")
manifest = json.loads(Path("reports/nci.json").read_text())
source = (root / "first_5K.smi").read_bytes()
assert hashlib.sha256(source).hexdigest() == manifest["input"]
assert rdBase.rdkitVersion == manifest["rdkit"] == "2025.09.3"
assert manifest["pin"] == "8b796f0e9e24d0e216baf42419806ed62f863ccf"
java = json.loads((root / "java.json").read_text())
cases = list(zip(source.decode().splitlines(), java, strict=True))
assert len(cases) == 4999

def graph(labels, edges):
    return tuple(labels), tuple(sorted(tuple(sorted(pair)) for pair in edges))

def replay(rows):
    lib = Indigo()
    assert lib.version().startswith("1.49.0.")
    flags = {}
    for line, row in rows:
        text, key = line.split()
        assert row["id"] == key and key not in flags and row["status"] == "ok"
        assert row["reference"]["sha"] == manifest["pin"]
        m = lib.loadMolecule(text)
        r = Chem.MolFromSmiles(text, sanitize=False)
        assert r is not None
        labels = [(a.atomicNumber(), a.charge()) for a in m.iterateAtoms()]
        left = graph(labels, [(b.source().index(), b.destination().index())
                              for b in m.iterateBonds()])
        right = graph([(a.GetAtomicNum(), a.GetFormalCharge()) for a in r.GetAtoms()],
                      [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in r.GetBonds()])
        assert left == right, key
        result = row["result"]
        atoms = result["table"]
        assert sorted((z, c) for z, c in labels if z > 1) == sorted(
            (a["z"], a["charge"]) for a in atoms if a["z"] > 1), key
        assert sum(c for z, c in labels) == sum(a["charge"] for a in atoms), key
        assert m.countBonds() == result["bonds"], key
        bad = [a.index() for a in m.iterateAtoms() if a.checkValence()]
        assert bool(m.checkBadValence()) == bool(bad), key
        flags[key] = bad
    return flags

first = replay(cases)
assert first == replay(reversed(cases))
assert {k: v for k, v in first.items() if v} == {"4563": [2, 3]}
assert "4563" in manifest["review"] and len(manifest["review"]) == 8
labels = [(6, 0), (7, 0), (8, 0)]
edges = [(0, 1), (1, 2)]
good = graph(labels, edges)
assert good == graph(labels, [(2, 1), (1, 0)])
assert good != graph(labels[:2] + [(9, 0)], edges)
assert good != graph(labels[:2] + [(8, -1)], edges)
assert good != graph(labels, [(0, 1), (0, 2)])
print(len(first), "records per order")
```

## Raw warnings and metal cleanup

The earlier [validation replay](chains.md#replaying-validation-after-parsing)
examined raw valence warnings within the eight rejections. Scanning
all 4,999 records found ten warnings on nine records. The additional
record, 3432, has a warning on carbon 4 yet passes normal sanitization.
To separate cleanup from validation, parse a fresh molecule for each
operation. Check for changes to bond types when only organometallic
cleanup runs. Compare normal sanitization with the same operation
disabled. Atom indices below start at zero.

| Record | Single bond converted to dative | Full sanitization | Without metal cleanup |
| --- | --- | --- | --- |
| 2110 | N 9 → Hg 12 | Properties failed | Properties failed |
| 3432 | C 4 → Fe 9 | Passed | Properties failed |
| Other seven rejections | None | Properties failed | Properties failed |
| Other 4,990 records | None | Passed | Passed |

Both processing orders gave the same result. A raw warning alone
would have overcounted sanitization failures. For record 2110 the
change of bond type was insufficient for the record to pass. This
diagnostic leaves the eight rejections open and supplies no judgment
about the intended coordination chemistry.

Use the same local files as above with RDKit 2025.09.3.

```python
from pathlib import Path
from rdkit import Chem, rdBase

import hashlib, json

if not __debug__:
    raise RuntimeError("Assertions required")
source = Path("reports/local/nci/first_5K.smi").read_bytes()
manifest = json.loads(Path("reports/nci.json").read_text())
assert hashlib.sha256(source).hexdigest() == manifest["input"]
assert rdBase.rdkitVersion == manifest["rdkit"] == "2025.09.3"
rows = source.decode().splitlines()
assert len(rows) == 4999
metal = Chem.SANITIZE_CLEANUP_ORGANOMETALLICS

def changes(lines):
    found = {}
    with rdBase.BlockLogs():
        for row in lines:
            s, key = row.split()
            raw = Chem.MolFromSmiles(s, sanitize=False)
            problems = Chem.DetectChemistryProblems(raw)
            assert all(p.GetType() == "AtomValenceException" for p in problems)
            idx = tuple(p.GetAtomIdx() for p in problems)
            m = Chem.MolFromSmiles(s, sanitize=False)
            Chem.SanitizeMol(m, sanitizeOps=metal)
            diff = []
            for b, c in zip(raw.GetBonds(), m.GetBonds(), strict=True):
                assert sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) == sorted(
                    (c.GetBeginAtomIdx(), c.GetEndAtomIdx()))
                if b.GetBondType() != c.GetBondType():
                    assert b.GetBondType() == Chem.BondType.SINGLE and c.GetBondType() == Chem.BondType.DATIVE
                    diff.append((c.GetBeginAtomIdx(), c.GetEndAtomIdx(),
                                 c.GetBeginAtom().GetSymbol(), c.GetEndAtom().GetSymbol()))
            flags = tuple(str(Chem.SanitizeMol(Chem.MolFromSmiles(s, sanitize=False), sanitizeOps=ops, catchErrors=True))
                          for ops in (Chem.SANITIZE_ALL, Chem.SANITIZE_ALL ^ metal))
            if diff or idx or flags != ("SANITIZE_NONE",)*2:
                found[key] = (idx, diff, flags)
    return found
first = changes(rows)
assert first == changes(reversed(rows))
assert set(first) == set(manifest["review"]) | {"3432"}
assert sum(len(i) for i, _, _ in first.values()) == 10
assert {k: d for k, (_, d, _) in first.items() if d} == {
    "2110": [(9, 12, "N", "Hg")], "3432": [(4, 9, "C", "Fe")]}
failed = "SANITIZE_PROPERTIES"
for key, (_, _, flags) in first.items():
    assert flags == (("SANITIZE_NONE" if key == "3432" else failed), failed)
print(len(first), "records with raw warnings")
```
