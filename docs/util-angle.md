# Circular arithmetic in com.actelion.research.util.Angle

The [utility class](../upstream/openchemlib/src/main/java/com/actelion/research/util/Angle.java)
is separate from the MMFF parameter and typing classes named Angle.
All three tests run with `python3 scripts/project.py test-java` in a
configured checkout. Angles use radians except for `toDegrees` and
the text rendered by `toString`. The actual interval is [−π, π).
The reversed inequalities in the class comment do not describe its
implementation. The single active in-tree use found in
[ExtendedMolecule.preferredTHStereoBond](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java)
passes already bounded bond angles to the primitive difference overload.
The discrepancies below do not establish a stereo assignment error.

## Arithmetic and trigonometry

[AngleNormalizationTest](../validation/java/src/test/java/AngleNormalizationTest.java)
covers the three constructors, public period, getter, setter, explicit
normalization, arithmetic with both argument types, self-aliasing,
degree conversion and string formatting. An integer-degree residue
oracle spans −360° to 360° in 15° increments. Independent unit-circle
coordinates at 30° intervals supply sine, cosine, tangent away from
poles and principal values of all three inverse functions. In particular,
`arctan(y, x)` takes both components, and both signs of zero on the
negative horizontal axis map to −π. Invalid arcsine and arccosine
arguments produce NaN. Null angle operands throw NullPointerException.
Absolute tolerances allow binary64 conversion and trig rounding, up to
4e−15 for tangent and 5e−14 for degrees. Exact endpoints and signs of
zero are asserted separately.

## Shorter arcs and angle-001

[AngleOrderingTest](../validation/java/src/test/java/AngleOrderingTest.java)
uses all ordered pairs on a 5° grid from −180° through 175°. A centered
integer residue of the change gives the direction on the shorter arc.
Exactly opposite integer pairs are left out of this grid comparison
because conversion to binary64 can break the tie. Two exactly
representable half-turn differences serve as strict tie controls.
Equality and NaN also yield neither direction.

For each of 1,260 ordered pairs spanning more than 180° in the raw
coordinates, both comparisons are false on the pin. The condition
requiring a negative value greater than π is impossible. Comparing
against −π instead recovers the shorter direction and keeps strict ties.
This directional relation is circular and is unsuitable as a total order.

## Differences, means and angle-002

[AngleDifferenceTest](../validation/java/src/test/java/AngleDifferenceTest.java)
checks both overloads on the same grid. For non-antipodal pairs, add
half the signed integer step to the starting angle to predict the
midpoint. Compare its two unit-circle components to avoid a spurious
failure at the wrap boundary. For an exact tie at −π and 0 the observed
mean is −π/2. A signed difference of either half-turn maps to −π.

Two whole turns minus zero give 2π through the raw overload and zero
through the object overload. Only a single turn is removed from the
raw difference. The candidate reduces operands separately for finite
inputs more than one revolution apart, including cases where subtraction
overflows. A decimal oracle represents the actual binary64 values
exactly, shifts by a half turn and computes a Euclidean residue. The
48 unwrapped challenges allow 2e−15 radians of circular error and require
the half-open range independently. The pin branch records its one-turn
correction separately. Nonfinite inputs retain the original behavior.

## Bounded normalization and angle-003

At 2⁶⁰ radians the next smaller double is 128 radians away. Subtracting
one turn rounds back to the input. Neither the constructor nor any
mutation reaching this loop can finish. The regular suite proves that
the step is ineffective without passing such an input to Angle.
Instead, it uses the exact binary64 whole turns ±16, ±32, ±64 and ±128
to expose drift in the terminating loop. The observed residues are
kept separate from the expected exact zero.

In a separate JVM with a two-second process limit, the draft example
printed the unchanged-step check and reached the timeout on all three
originals. All three patched runs printed −1.2007557997541483 and exited.
The patch takes a remainder beyond one turn, then applies the endpoint
rules once. Infinite inputs yield NaN. All reductions here use the
class's binary64 period. This is a different numerical problem from
high-precision reduction against the mathematical constant 2π at
astronomical arguments.

A disposable Java probe used `SplittableRandom(3271)`, 100,000 samples
per range, in the order below. Multiply `2 * nextDouble() - 1` by the
range in turns, then by the binary64 period. Compare the original
bounded loop to the isolated candidate.

| Maximum absolute turns | Bit changes | Largest circular change in radians |
| ---: | ---: | ---: |
| 1 | 0 | 0 |
| 2 | 0 | 0 |
| 4 | 0 | 0 |
| 16 | 27,029 | 3.56e−14 |
| 128 | 90,755 | 1.65e−12 |

Using 5,000 pairs of successive `nextLong()` bit patterns as doubles,
skipping nonfinite pairs, normalization of the first value agreed
exactly with the decimal residue for 5,000 cases after that sweep.
A separate difference run from the same seed without the sweep had
4,996 finite pairs and maximum circular error below 6.67e−16.

## Replays

The utility source matches across pin 8b796f0e, release 2026.12.2 and
snapshot 4a80692d. All seven assertion-enabled JUnit methods passed
twice on the pin and once on each other build. Switching the three
expectations alone gave exactly three failures on every original.
Each isolated candidate with only its corresponding expectation
changed passed all seven methods, as did the combined patches with all
three changes. Upstream review is pending. The Rust implementation
gate remains closed.
