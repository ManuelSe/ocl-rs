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

## Reproduction

After setup run the following commands from the repository root.

```sh
python3 scripts/test_pose_paths.py
python3 scripts/pose_paths.py
cmp reports/pose-paths.json reports/local/pose-paths.json
```

The [probe](../validation/ensembles/PosePathProbe.java) reuses the
existing fixture and restores the static seed on exit. The [driver](../scripts/pose_paths.py)
runs the first schedule in one JVM and the second in three JVMs, then
checks every frame. The [summary](../reports/pose-paths.json) identifies
the input digests. The two large text captures stay in reports/local.
The probability bounds assume independent blocks. Distinct deterministic
seeds do not establish this assumption.

## Interpretation

A score or position reconstructed from the reported state can agree
even if the wrong rotation was selected. A [separate follow-up](pose-search.md) on the
first 2,048 blocks exposed the effect of [alignment-002](alignment-audit.md).
All 1,943 initial rotations passed. All 3,457 later rotations failed on
the pin. Applying just the multiplication change from [#220](https://github.com/Actelion/openchemlib/pull/220)
to the pin removed these differences. This is additional evidence for
the known discrepancy. No block was excluded from the original protocol.

## Results on 8b796f0e

Both captures of 131,072 frames were byte identical. All 144 bounds
passed. The largest single-position upper bound was 0.023969 for
translation at position eight. Translation then rotation at positions
five and six gave the largest transition bound, 0.024016. Both are
rounded upward. The common radius was 0.017702 and the planned power
lower bound was 0.99505.

No move was unchanged. There were 15,982 individual torsion values
below −π across the frames, counting values retained across subsequent
moves. Periodic geometry remained consistent. Maximum errors were
below 4.0 × 10⁻¹⁵ Å and 2.2 × 10⁻¹⁴ PLP units. The four control tests
include a rotated structure with a shifted pivot, displacement of a
hydrogen, a changed score and a redistribution with unchanged total.
