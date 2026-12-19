# Numerical and model checks

## Historical comparison

Run `python3 scripts/project.py history-java` after setup with full submodule
history. The parent and merge of [PR 184](https://github.com/Actelion/openchemlib/pull/184)
differ only in BondAngleSet. The command archives each revision separately,
builds the historical sources with the same reduced POM and verifies the
actual JAR location in each JVM. The local artifact filename follows the
build recipe. Use the Git revisions in the [measurements](../reports/bridge-history.json)
for version identity. Each build runs twice in fresh JVMs. The current
pin independently runs the corrected case twice in BridgeTest.

[Issue 183](https://github.com/Actelion/openchemlib/issues/183) supplies the
parent SMILES C1C2CC1C2, seeds 1, 42 and 123, likely-random strategy and
400 torsion sets. Stop after ten conformers or exhaustion. The observed
two per seed are correlated. No minimization or best-of selection occurs.
Indices 1 and 3 are the two three-connected carbons before counting H.
Five carbons each give six unordered angle pairs with explicit H.
A zero angle forces two bonds onto the same ray. Five such targets occur
on the parent and none on the merge.

For two equal bridge bonds of length L and included angle A, the chord is
2 L sin(A/2). Taking a deliberately broad local screening model of
1.45–1.60 Å and at least 65 degrees gives 1.56–3.20 Å. The relaxed lower
screen of 1.50 Å detects severe collapse. These heuristic limits require
review and cannot establish accurate structure. The old-build failure
control requires every sampled distance below 1.40 Å. The observed ranges
were 0.862–1.161 and 1.793–1.850 Å respectively. Substituents, unsaturated
controls, strain energies and distributions need separate evidence.

## MechanicsTest

MMFF94 on explicit-H acetic acid from conformer seed 42 exercises seven
nonempty term families. Perturb coordinate i by 0.03 sin(i) Å to move off
stationary points. Compare raw per-term derivatives at every coordinate
with central differences at 1e-5 and 1e-6 Å. The provisional error allowance
2e-5 times (1 + absolute slope) in kcal/mol/Å allows subtraction error,
second-order truncation and rounding in model constants. The optimizer
rescales gradients, so the check uses each EnergyTerm directly. Sum the
energies, rotate 90 degrees about z and translate by (2,3,-4) Å. Absolute
bounds of 1e-9 and 1e-8 kcal/mol allow floating-point summation and
coordinate subtraction error. Changing a single x value by 0.2 Å must
break invariance. Methane supplies four equivalent stretches, six angle
terms, zero stretch energy at equilibrium and constrained carbon during
minimization. Broader element, charge, parameter and convergence studies
remain open.

## FingerprintTest

FFP512 version 1.2.1 stores the first key in the sign bit of word zero.
Recompute the key predicates with plain searches and check every bit
including padding. This shares the search algorithm. A manually packed
vector independently checks both hex decoders, negative words and
intersection 2 divided by union 4. A zero-length array is a failure.
Two all-zero full vectors give an undefined quotient characterized as NaN
only for this explicit check. Reversed alcohol chains test cLogP increments
and solubility under a different addition order. A 1e-5 allowance covers
single-precision addition of a few unit-scale terms. Xenon retains a
missing-increment sentinel. No experimental accuracy or out-of-domain
predictive claim follows from model consistency.
