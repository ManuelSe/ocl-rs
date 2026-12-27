# Bond rotation and Metropolis moves

## structurecalc-008

[StructureRotationTest](../validation/java/src/test/java/StructureRotationTest.java)
uses the axis from the first to the second endpoint of
[StructureCalculator.rotateBond](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/calculator/StructureCalculator.java).
Angles are in radians and positions in Å. The existing method places
the first endpoint in a visited set, invokes `dfs` at the second and
rotates the visited atoms about that line with `Coordinates.rotateC`.
The traversal is commented out and returns −1. Only the first endpoint
is left in the set. This explains why even a valid four-carbon chain
stays put with fresh, neighbor, ring and CIP helper states.

The proposed change selects the covalent substituent on the second
side with `getSubstituent`. This matches the original traversal direction
and the nearby definition of a rotatable bond as an acyclic single bond.
The public DFS stubs are left alone. No active invocation of `rotateBond`
was found in the pinned or current Java sources. The effect is exposed
through the public API.

### Scope and invariants

- Keep the endpoints fixed. A positive turn about x sends the transverse
  pair (y,z) to (y cos θ + z sin θ, z cos θ − y sin θ), using the existing
  [coordinate convention](coordinates.md). A positive quarter turn takes
  (1,0) to (0,−1). Reverse the endpoints and the other terminal moves to
  positive z. The test covers three axes, four helper states, two directions
  and four angles, each followed by its inverse.
- About (1,1,1) a positive third turn maps (x,y,z) to (y,z,x). Check a
  translated triangle attached by a bridge, then a tetrahedral center with
  F, Cl and Br. The latter changes its coordinate encoding while preserving
  its CIP label and IDCode. A fresh encoder must agree with the cache.
- The graph copy protects explicit H during query handling and uses a
  hydrogen index map before neighbor preparation. This costs an additional
  molecule and linear auxiliary space. Original atom indices, map numbers,
  masses, names, ligand flags and partial charges stay attached to their
  positions in the list. Attached H and D travel with the selected side.
  Implicit H have no separate coordinates. Metal coordination edges are
  excluded from traversal, leaving the sodium contact and chloride fixed.
- A missing bond, double bond, ring axis, axis with no further atoms,
  zero angle or coincident endpoints leaves positions unchanged. A ring
  attached by a separate bridge moves intact. The zero-axis guard also
  avoids the pin's diagnostic from normalizing a null vector. The tests
  concern finite ordinary molecular coordinates. No conformational
  feasibility or energetic suitability of a requested turn is inferred.

### Permutation experiment

Use the first six roles from `explicitHydrogens` in the test. Keep edges
2–5, 0–1, 1–2, 2–3 and 2–4 in that insertion order. Try all 720 atom
orders, both directions about 1–2, ordinary H or D at 5, and either the
3D structure or a planar query fragment. Use fresh, neighbor or CIP
preparation. For explicit preparation protect H and recover the indices
from the map numbers. Read the positions after preparation. In an initial
comparison 96 planar CIP cases were redrawn before rotation when the first
two positions coincided. Using the actual input positions at the call
boundary resolves those cases without changing the tolerance.

For a unit forward axis n, origin o at atom 1 and r = p − o, the target
after a quarter turn is `o + n (n · r) + r × n` for roles 3, 4 and 5.
The reverse turn uses the opposite sign and moves role 0 only. On the
pin none of 17,280 selections completed the required rotation. All passed
with the isolated change on the pin and cumulative build. Maximum absolute
position error was 3.0e−16 Å against a 1e−12 Å bound. No fixed-side atoms
moved beyond the bound in any run.

## Seeded Metropolis proposals

[MetropolisRotationTest](../validation/java/src/test/java/MetropolisRotationTest.java)
exercises all five public calls in `MetropolisMonteCarloHelper`. The
constructor in `FlexibleShapeAlignment` is commented out. This coverage
concerns direct use of the helper. An initialization result of false
is respected for seven graphs without an eligible rotor.

For an n-carbon chain there are n−3 rotors in bond order. Bond b, indexed
from zero, splits the chain after b+1 carbons. Its raw relevance is twice
the smaller carbon count divided by n, stored as a float. The masked
terminal bonds supply zeros to the helper's minimum calculation. With
peak relevance R the unsigned step in degrees is 60 − 55 × relevance/R.
A single rotor therefore gets 5°. This models the existing masked range.
No alternate normalization is imposed.

Replay Java Random seed 1234, drawing the sign before the eligible bond
index. Seven chain lengths with implicit or explicit H, two initializations
and 96 moves give 2,688 proposals with immediate reversals. Every rotor
must be visited. Verify the signed dihedral change from projected terminal
vectors, leaving the other internal angles unchanged. Independently
rotate the smaller fragment by decomposing each displacement into
parallel and perpendicular parts. A tie permits either side with the
appropriate sign. Every atom including H is checked after the move and
after undo. The 2e−12 absolute limits in Å or radians allow for repeated
roundoff. An 80-step chain interleaves proposals and decisions. Each
rejected step must restore the previous accepted pose.

For a loss d in the dimensionless similarity score and a uniform draw U,
the decision criterion is `d < −0.0043 log U`. The test compares 768
decisions 1e−11 above or below that boundary using three common offsets.
Strict improvement consumes no draw. Equal scores consume one and are
accepted. The fixed sequence also includes large losses. These are
deterministic decision checks, independent of distribution fitting.

## Verification

The pinned Maven run with `-Dtest=MetropolisRotationTest,StructureRotationTest`
and direct JUnit runs with assertions enabled exercised nine tests.
On 8b796f0e, 2026.12.2, 4a80692d and local cumulative 66e4b665, all nine
passed on the original and isolated corrected builds with their respective
expectations. Corrected checks on unchanged builds failed `orientedBridge`,
`obliqueRingSubstituent`, `handednessAndEncoding` and `explicitHydrogens`.
The Java 8 example printed 0.0 before and −1.0 after on every build.

A 72-test panel including existing molecule, fragment and rotation controls
passed on the pin, with this change alone, with the seven earlier
[structure](structure-calculator.md) and [selection](structure-selection.md)
proposals and with all eight together. Separate negative controls changed
the undo sign, temperature, traversal map or rotation sign. Every mutation
was detected. The proposed change awaits review.
