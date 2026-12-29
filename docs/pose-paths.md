# Eight consecutive flexible docking proposals

## Protocol before collection

Use the [explicit pentane fixture](flexible-moves.md) with the same
methane scoring partner, grid and initial coordinates. For each of
16,384 blocks take the first six SHA-256 bytes of the ASCII string
`ocl-pose-path-v1/i` as an unsigned big-endian seed, with decimal i from
0 to 16383. Require distinct nonzero seeds disjoint from the rigid and
flexible first-move schedules. Reflect z on odd i. Use a fresh pose per
block, no constraints, acceptance, minimization or filtering. Invoke
randomPerturbation eight times on the same pose. Retain the eight
states, Cartesian coordinates and PLP scores. Repeat with a different
JVM partition and require byte identity. Count the first capture once.

## Sampling endpoints

Use four mutually exclusive categories, translation, rotation, first
torsion and second torsion. With the continuous proposal model their
probabilities are 1/3, 1/3, 1/6 and 1/6 respectively. Count an unchanged
state in rotation because of its small-angle cutoff and report it
separately. This cannot distinguish a skipped rotation from an exactly
zero translation or torsion. At each of eight positions test all four
probabilities. At each of seven transitions test all 16 ordered pair
probabilities against the product of the two category probabilities.
The 144 proportions each have 16,384 independent seed blocks as their
denominator. Correlations between endpoints in a block are allowed.

Use a two-sided Hoeffding radius R = sqrt(log(288/0.01)/(2 × 16384))
and require every absolute difference plus R below 0.036. At the target
probabilities the simultaneous power lower bound is
1 − 288 exp(−2 × 16384 × (0.036 − R)²), above 0.99. This is a development
screen for large sampling errors. It does not address equilibrium,
independence at other lags, scoring quality or docking accuracy.

## Independent physical checks

Require finite data and one or zero changed components per proposal,
treating each three-vector as one component. Translation increments
must fit inside the 2 Å ball. Compare torsions modulo 2π while reporting
raw values below −π. Rebuild from the original geometry at every step.
Rotate the two disjoint ethyl ends about their axes by the two signed
torsion differences, then rotate about the original all-site centroid
using Rodrigues' formula and add the current shift. Recompute the five
carbon pair contributions. Retain the existing limits of 1e−9 Å per
site and 1e−9 PLP units. Reject mixed moves, wrong centroid, changed
scores, displaced hydrogens, misordered keys, missing frames and
altered transition counts. Do not replace an unsuccessful block.
