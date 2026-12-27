# Pose proposals and L-BFGS stopping conditions

## Pose geometry

[MonteCarloPoseTest](../validation/java/src/test/java/MonteCarloPoseTest.java)
exercises [MCHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/optimization/MCHelper.java).
The pose vector contains three translations in Å, an exponential map in
radians and rotatable bond angles in radians. A proposal changes this
vector in place. The caller, such as
[LigandPose](../upstream/openchemlib/src/main/java/com/actelion/research/chem/docking/LigandPose.java),
applies it to the molecule separately.

- The equal-weight radius of gyration squared equals the sum of squared
  pair distances divided by the square of the site count. For the three
  heavy atoms of ethanol the squared distances are 2.25, 2.21 and 5.96 Å².
  An explicit hydroxyl H is excluded by convention. Translation, rotation,
  reflection and uniform scaling check the transformation law.
- The scripted translation first rejects a point on the sphere, then
  adds (1, −1, 0) Å. A 0.375 displacement along z at a radius of 0.75 Å
  produces a one-radian turn from identity. Absolute tolerance 2 × 10⁻¹⁴
  covers binary64 coordinate and trigonometric rounding. Composition
  with an existing rotation has separate [controls](alignment-audit.md).
- With a torsion list, an empty list or no rotatable bonds prevents a
  move. Replacing the helper and list selects only pentane's second
  torsion. With a null list, the first torsion can also move. The pin
  wraps positive overflow but keeps −5π/4, equivalent to 3π/4. Both
  sine and cosine are checked. The acceptance check distinguishes a
  score loss of one temperature unit at exp(−1) from its immediate
  predecessor. An improvement consumes no random draw.

**force-011** is reproduced with water, methane and a sodium ion.
Each has one heavy atom, so its distance from the centroid is zero.
With seed 1024 the rotation branch divides by this radius. All three
angular components become NaN. The candidate leaves the pose unchanged
after the vector draw, preserving subsequent random numbers. Skipping
the move is a proposed convention for an undefined angular scale.
Empty conformers and invalid input coordinates are outside these tests.

## Analytic objectives

[LbfgsBoundaryTest](../validation/java/src/test/java/LbfgsBoundaryTest.java)
uses [OptimizerLBFGS](../upstream/openchemlib/src/main/java/com/actelion/research/chem/optimization/OptimizerLBFGS.java)
with an `Evaluable` that copies its state and writes the supplied gradient.
The optimizer returns the state vector. The package-private
[Lnsrch](../upstream/openchemlib/src/main/java/com/actelion/research/chem/optimization/Lnsrch.java)
is exercised through optimization, including the failed-search path.

- Squared norm, Euclidean norm and RMS are 25, 5 and 2.5 for three
  four-vectors. The empty vector has squared norm zero and NaN RMS.
- A translated quadratic with diagonal 4 and 3 in either order and
  off-diagonal ±1 has its unique minimum at the supplied center.
  Its smallest eigenvalue (7 − √5)/2 exceeds two. An RMS gradient
  below 10⁻⁵ bounds position error by √2 × 10⁻⁵ / 2 and excess
  objective by 5 × 10⁻¹¹.
- Zero iterations and zero dimensions preserve the state. One iteration
  from (1, 0) on the unit quadratic takes the initial 0.1 step. For a
  start at 10⁻⁷ and tolerance 10⁻⁹ the minimum step 10⁻⁶ overshoots
  the optimum. The pin makes two attempts and restores the original
  point on each of three failed searches. The move count records that
  implementation policy.

**force-012** occurs for a zero RMS tolerance. The constructor documents
no lower bound. Existing docking and alignment callers use 0.001. On
x²/2, starts at 0.05 and −0.1 reach zero in one step. Starting at zero
needs no step. In all three cases the strict comparison misses equality
at zero. Normalizing the zero search direction then produces a NaN state.
The candidate stops at computed RMS zero. A positive tolerance retains
its strict comparison, including equality and one representable step
below. This is a numerical stop, with no claim that every stationary
point is a minimum. Squaring tiny components can also underflow to zero.
Negative tolerances and nonfinite inputs have no new contract.

## Reproduction

Run `python3 scripts/project.py test-java` in a configured checkout.
Focused `javac -proc:none` and `java -ea -jar <junit-console> execute`
runs passed 11 tests twice on pin `8b796f0e`, on release 2026.12.2 and
on `4a80692d`. Both corrected expectations failed against unchanged
builds. Matching expectations passed with each Java 8 patch in isolation
and with both together. Both draft examples were run on each build and
its corresponding isolated fix.

Per build, paired checks found no differences in 1,024 proposals across
CC, CO, CCO and CCCCC with seeds 72i for i from 0 through 255. Each
comparison included the next random long. States and move counts were
unchanged in 1,152 positive-tolerance runs on kx²/2 + c across six
starts, four curvatures, three offsets, four tolerances and four budgets.
Scratch mutations replacing strict comparisons with inclusive ones,
using a sample variance divisor and suppressing torsion updates were
detected. Independent scientific review remains pending.
