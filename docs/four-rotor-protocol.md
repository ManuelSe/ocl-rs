# Four rotors and chain folding

Use synthetic 1-chlorohexane, a development structure. Start the
chain at the methyl carbon, at chlorine or at carbon three. The
heavy atom indices from the methyl end are as follows.

| SMILES | Path |
|---|---|
| CCCCCCCl | 0 1 2 3 4 5 6 |
| ClCCCCCC | 6 5 4 3 2 1 0 |
| C(CCCCl)CC | 6 5 0 1 2 3 4 |

Use 16,384 paired blocks, taking six leading bytes of SHA-256 of
ASCII ocl-four-rotors-v1/i as a big-endian seed for i from 0 to
16,383. Require distinct nonzero seeds. Start a fresh generator for
each traversal and each of pure and adaptive random sampling. Allow
400 torsion sets, no cache and no fragment minimization. Require four
rotors and 81 possible conformers. Record 82 slots, requiring a first
return and final exhaustion. Carry null forward in every later slot.
Repeat with four and six workers. Require byte identity.

Order all coordinates from the methyl end and check graph and element
identity. Use the [earlier signed sectors](two-rotors.md) in base
three with the methyl end most significant. Require finite points
and track boundary ties. State 81 denotes exhaustion. Also score
whether a pose exists with straight-line distance from the terminal
methyl carbon to chlorine strictly less than each of 4, 5, 6 and
7 angstrom. These overlapping indicators measure compactness without
alignment. An exhausted stream scores zero on each distance test.

For all three traversal pairs compare the probability of each of
82 states and four distance events in each slot within each mode.
Keep a common denominator including exhausted streams. The 42,312
paired differences have range width two. Assume independent seed
blocks only. Use simultaneous 99% two-sided Hoeffding intervals
of radius sqrt(2 ln(84624 / 0.01) / 16384). Require every interval
strictly within ±0.09. At zero effect the union bound on failure
is 84624 exp(−16384 (0.09 − radius)² / 2), below 0.01. Report failures
without replacing inputs or enlarging margins. This compares sampling
under traversal changes within a strategy. It cannot establish
physical conformer populations, individual trajectory equivalence
or performance on held-out molecules.
