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

## NCI development panel

With the same environment, run `.cache/comparison/bin/python scripts/nci.py`
after build-java. Use the entire unmodified NCI first_5K.smi shipped inside
RDKit 2025.09.3. Acquired 2026-12-19 from the installed PyPI distribution.
The original NCI release and standalone redistribution terms are unverified.
Keep raw inputs and per-row Java captures local under reports/local/nci.
No sampling, filtering, deduplication or holdout. The [aggregate report](../reports/nci.json)
retains the file checksum, input IDs requiring review and atom count bins
of width ten named by inclusive lower edge.

The file contains 4,999 records with 4,900 distinct SMILES. All Java inspect
responses matched on reversed input with batch size 13 after forward
batches of 64. All IDCodes survived decoding and recoding in batches of 32.
Compare sorted heavy atomic numbers, net charge and total bond count for
the 4,991 structures sanitized by RDKit. No differences on those fields.
RDKit rejected eight records at explicit valence checks involving N, Al,
Si, O, Be or P. Retain all eight as unresolved toolkit differences.
Successful parsing by Java alone implies no chemical acceptance.

A separate diagnostic replay with RDKit sanitization disabled parsed all
eight rejected strings. DetectChemistryProblems reported atom valence
exceptions on each. Element multisets, net charges and bond counts of
those raw graphs agreed with Java. This isolates the difference to
sanitization in this panel and leaves chemical validity open.

## Replaying validation after parsing

The same NCI command runs [NciValidation](../validation/differential/NciValidation.java)
twice in separate JVMs. Each record has a fresh parser with seed 20261219.
The captured rows must agree, including format order, IDCode, first
validation error and closest separation divided by mean bond length.
These are development observations. The classifier checks error precedence
against quantities read from the parsed molecule. It does not independently
establish the correct valence of a coordinated metal.

| First result of Java validate | All records | Among the eight RDKit rejections |
|---|---:|---|
| Separation below 0.25 of mean bond length | 4 | None |
| Occupied valence exceeds corrected maximum | 26 | 2917, 3249, 4563, 4650, 4651 |
| Unbalanced charge | 183 | 4844 |
| Pass | 4,786 | 2110, 3402 |

Among the eight rejections RDKit reports nine explicit-valence
complaints. The [full scan](nci-readers.md#raw-warnings-and-metal-cleanup)
adds one raw warning on a record that passes after cleanup. Both oxygens of 4563 are flagged. For 2110 and 3402 the
parser supplies abnormal valences of five for N and six for Si. The Java
occupied valence and corrected maximum are both six in each case. For
4844 the phosphorus has an abnormal setting of six and the charge sum
is +1. Errors for 3249, 4650 and 4651 precede a nonzero charge check.
All eight remain under scientific review.

An exploratory search over 128 sequential and 8,192 pseudorandom seeds
identified a contrasting layout of 2572. The two additional replays use
seed 1 (ratio 0.38126, valid) and 8947552341793850120 (0.12134, distance
failure). Both retain the same IDCode as the seeded panel record. These
seeds were selected adaptively and cannot estimate a failure rate.
Swapping errors while preserving totals, changing one identity and dropping
a row must each fail the comparison. Only the local directory contains raw
captures and detailed atom-level diagnostics.

The [third-reader replay](nci-readers.md) adds an Indigo comparison
with the raw RDKit graph and the available Java atom and bond summaries.
