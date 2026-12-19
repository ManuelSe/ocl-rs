# Exhaustive CNO chain comparison

After setup run `python3 scripts/chains.py` for lengths 1–9 in CI.
Reproduce the [larger comparison](../reports/chains.json) in an isolated
Python 3.12 environment from the project root.

```sh
python3 -m venv .cache/comparison
.cache/comparison/bin/pip install rdkit==2025.9.3 numpy==2.5.5 pillow==13.0.0
.cache/comparison/bin/python scripts/chains.py --max-atoms 11 --rdkit
```

Each SMILES is its stable case ID. Enumerate the Cartesian powers of C,N,O
in that order, increasing length, with no branches, charges or multiple
bonds. Keep every input, including reversals. This project-generated
development corpus has no external source data, random sampling, exclusions
or holdout. The generator retains raw lines and two Java captures in
reports/local/chains-11. UTF-8 TSV fields are input, per-atom implicit H
digits in zero-based traversal order, bond count and IDCode. The comparison
is exact. Each JVM has a 512 MiB heap and a 300 second limit.

A neutral chain has n−1 single bonds. Subtract the incident edges at each
site from valences 4, 3 and 2. The only path symmetries are identity and
reversal. Thus the number of distinct labelled-by-element paths at length n
is (3^n + 3^ceil(n/2))/2 by counting palindromes. Require one IDCode per
orbit, no collisions, exact agreement on all H counts and the same partition
under RDKit canonical SMILES. Reject missing records and parse failures.
The 265,719 inputs gave 133,587 classes. This includes unstable structures
and tests graph conventions only. The sample has no rings, stereochemistry,
branching, realistic distribution or experimental labels.
