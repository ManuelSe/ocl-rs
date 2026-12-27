# RF density interpolation and score outputs

## Stored and synthetic values

[RfKnowledgeTest](../validation/java/src/test/java/RfKnowledgeTest.java)
checks the packaged [RF database](../upstream/openchemlib/src/main/resources/resources/rfInteractionDB.bin).
Its SHA-256 was
`4e0b186c13a894290a33f377179baeafc85b3f9a75bb8f3af10f21177518179a`
in the pin, release and snapshot. All 3,482 keys unpack into a ligand
type in the low 16 bits and a protein type above it. Both directional
values are finite and positive. Their geometric mean matches the raw
score to a relative tolerance of 4 × 10⁻⁸, allowing a binary32 product
before the square root. That precise rounding sequence is also checked.
These are observations about the stored model and numerical convention.
The training corpus and calibration have not been validated here.

Tests create a separate knowledge base for replacements, missing keys,
directional uncertainty and synthetic density grids. The round trip
uses a temporary file written by the test. Altering the source instance
after loading leaves the copy unchanged. The pin returns an empty
instance for an absent file. The shared singleton is read only.

## Interpolation

[RfDensityGridTest](../validation/java/src/test/java/RfDensityGridTest.java)
checks [DensityMapsWithDistances](../upstream/openchemlib/src/main/java/org/openmolecules/chem/interaction/rf/RFKnowledgeBase.java)
on 36 × 36 grids. Angle and unsigned torsion are in radians. Bin
centers are 2.5° through 177.5° at 5° intervals.

**docking-005** concerns both the density and the detailed report. A
unit ramp starting at 1 returns 1.5 at zero and approaches 2 from
below the first center, then returns 1 at the center. Java integer
conversion truncates the negative half-bin coordinate toward zero.
At 7.5° differing arithmetic for index and weight also selects 1
instead of 2. The candidate derives both quantities from the same
position, limited to the first and last centers. Lower-edge clamping
matches the existing upper-edge convention.

For independent interpolation controls, let x and y be the zero-based
positions on these axes. The short slice is 10 + 2x + 3y and the long
slice is 45 + 3x + 2y. Linear interpolation must reproduce each plane
within the grid. The slices are normalized by 10 and 25 and blended at
relative distances from −0.25 to 0.25 Å. Beyond each endpoint 0.1 Å
is free of penalty. Over the following 0.2 Å the multiplier decreases
linearly to zero. The final floor is 0.01. The JUnit grid checks 832
combinations and verifies unsigned byte values including 255.

A scratch sweep used relative distances −0.25, −0.125, 0, 0.125 and
0.25 Å. Absolute tolerance 10⁻¹² covers rounding of angles, weights and
normalization. All three builds yielded the following mismatch counts.

| Sampling | Unchanged | Candidate |
| --- | ---: | ---: |
| All center pairs | 355 / 6,480 | 0 / 6,480 |
| Integer-degree pairs from 0 through 180 | 5,385 / 163,805 | 0 / 163,805 |

## Scoring and output arrays

[RfScoringTest](../validation/java/src/test/java/RfScoringTest.java)
uses [RF contacts](rf-geometry.md) from a pair of ethanol molecules
and a pair of waters. Synthetic directional values 4 and 9 give raw
score 6. Uniform normalized densities 2 and 4 give the effective
factor exp(0.33 × log 8). It scales the score and the uncertainty 0.25
equally. Missing scores produce NaN and leave both arrays unchanged.

**docking-006** occurs for a valid score with at least one missing map.
The packaged water geometry has no density map. The pin returns the
positive raw score and its uncertainty but leaves the geometry holder
unchanged. Its previous value can contradict both returned numbers.
The only effective multiplier for this unscaled positive score is 1.
The candidate writes 1 to a supplied holder and preserves null handling.
The original API gives no separate missing-map marker contract. A caller
using the previous array contents as a sentinel would need to check
`getDensityMap` directly. This compatibility choice awaits review.

## Verification

Run `python3 scripts/project.py test-java` after integration.
Focused `javac -proc:none` and `java -ea -jar <junit-console> execute`
runs passed seven tests twice on pin `8b796f0e`, on release 2026.12.2
and on snapshot `4a80692d`. Corrected assertions failed the two targeted
methods on unchanged builds. Each isolated Java 8 overlay and the
combined scoring fixes with docking-004 passed the matching checks.
Both examples were executed on all three parents and the corresponding
isolated and combined scoring patches. Changing the minimum density,
score exponent and key extraction in a scratch build failed five tests.
